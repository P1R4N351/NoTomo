/* SPDX-License-Identifier: AGPL-3.0-or-later */
/* NoTomo v1.0.0: Receive-only multi-band coherent-aperture, GTD diffraction
 * exponent (gamma), carrier-normalized Doppler spur filter, and 2D bistatic
 * ellipsoid cellular tomograph for bare ESP32-S3. */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "esp_heap_caps.h"
#include "esp_sdr/esp_sdr.h"
#include "freertos/FreeRTOS.h"
#include "freertos/task.h"
#include "noscatter.h"
#include "notomo.h"
#include "nvs_flash.h"
#include "sdr_os.h"
#include "watcher_trial.h"

#define NT_FRAME_CYC     2400000ULL
#define NT_SPAN_LEAD_US  50U
#define NT_BURST_LEAD_US 22U
#define NT_WAIT_US       6000U
#define NT_N_FRAMES      512
#define NT_JSON_SZ       8192U
#define NT_FULL_JSON_SZ  36864U

static const uint32_t g_bands[4] = { 2120000U, 1937500U, 2605000U, 2650000U };

typedef struct {
    noscatter_ws_t *ns_ws;
    notomo_scene_t *scene;
    notomo_ws_t    *nt_ws;
    uint32_t       *span_words;
    int16_t        *span_iq40;
    char           *json;
    char           *band_json;
    char           *bands_raw_json;
    size_t          bands_raw_pos;
    char           *full_json;
    size_t          full_pos;
    int32_t         seed_ppb;
} nt_app_t;

static void *psram_calloc(size_t n, size_t sz) {
    void *p = heap_caps_calloc(n, sz, MALLOC_CAP_SPIRAM | MALLOC_CAP_8BIT);
    if (!p) { p = heap_caps_calloc(n, sz, MALLOC_CAP_8BIT); }
    return p;
}

static void jcat_buf(char *dst, size_t cap, size_t *pos, const char *s) {
    if (!dst || !pos || !s || *pos + 1U >= cap) { return; }
    const size_t rem = cap - *pos;
    const int w = snprintf(dst + *pos, rem, "%s", s);
    if (w > 0) { *pos += ((size_t)w < rem) ? (size_t)w : (rem - 1U); }
}

static bool alloc_app(nt_app_t *app) {
    memset(app, 0, sizeof(*app));
    app->ns_ws = (noscatter_ws_t *)psram_calloc(1U, sizeof(*app->ns_ws));
    app->scene = (notomo_scene_t *)psram_calloc(1U, sizeof(*app->scene));
    app->nt_ws = (notomo_ws_t *)psram_calloc(1U, sizeof(*app->nt_ws));
    app->span_words = (uint32_t *)psram_calloc(ESP_SDR_RX_SPAN_MAX, sizeof(uint32_t));
    app->span_iq40 = (int16_t *)psram_calloc(ESP_SDR_RX_SPAN_MAX * 2U, sizeof(int16_t));
    app->json = (char *)psram_calloc(NT_JSON_SZ, sizeof(char));
    app->band_json = (char *)psram_calloc(NT_JSON_SZ, sizeof(char));
    app->bands_raw_json = (char *)psram_calloc(NT_FULL_JSON_SZ, sizeof(char));
    app->full_json = (char *)psram_calloc(NT_FULL_JSON_SZ, sizeof(char));
    return app->ns_ws && app->scene && app->nt_ws && app->span_words &&
           app->span_iq40 && app->json && app->band_json &&
           app->bands_raw_json && app->full_json;
}

static void free_app(nt_app_t *app) {
    if (!app) { return; }
    free(app->ns_ws); free(app->scene); free(app->nt_ws);
    free(app->span_words); free(app->span_iq40);
    free(app->json); free(app->band_json);
    free(app->bands_raw_json); free(app->full_json);
}

static bool burst_stats(enum esp_sdr_rate rate, int *max_abs_out, float *rms_out) {
    struct esp_sdr_rx_burst b = { 0 };
    if (esp_sdr_rx_capture_at(rate, 2048U, &b, 0ULL, 0U, NULL) != 0 ||
        !b.words || b.count < 256U) { return false; }
    float si = 0.0f, sq = 0.0f, s2 = 0.0f;
    int max_abs = 0;
    for (size_t k = 0U; k < b.count; ++k) {
        const int ii = (int)esp_sdr_rx_i(b.words[k]);
        const int qq = (int)esp_sdr_rx_q(b.words[k]);
        const int ai = (ii < 0) ? -ii : ii, aq = (qq < 0) ? -qq : qq;
        if (ai > max_abs) { max_abs = ai; }
        if (aq > max_abs) { max_abs = aq; }
        si += (float)ii; sq += (float)qq; s2 += (float)(ii * ii + qq * qq);
    }
    const float cnt = (float)b.count;
    const float var = (s2 / cnt) - ((si / cnt) * (si / cnt) + (sq / cnt) * (sq / cnt));
    *max_abs_out = max_abs;
    *rms_out = (var > 0.0f) ? sqrtf(var) : 0.0f;
    return true;
}

static int lock_gain(uint32_t f_khz, int lpf, enum esp_sdr_rate rate) {
    static const int gains[7] = { 52, 48, 44, 40, 36, 32, 28 };
    (void)esp_sdr_rx_set_lpf(lpf);
    (void)esp_sdr_set_freq_khz(f_khz);
    for (int i = 0; i < 7; ++i) {
        if (esp_sdr_rx_set_gain(gains[i]) != 0) { continue; }
        int ok_b = 0, good_b = 0;
        for (int n = 0; n < 3; ++n) {
            int max_abs = 0;
            float rms = 0.0f;
            if (!burst_stats(rate, &max_abs, &rms)) { continue; }
            ok_b++;
            if (max_abs < 200 && rms <= 32.0f) { good_b++; }
        }
        if (ok_b >= 2 && good_b >= 2) { return gains[i]; }
    }
    (void)esp_sdr_rx_set_gain(28);
    return 28;
}

static int capture_span(enum esp_sdr_rate rate, uint64_t at_cyc, uint32_t max_wait_us,
                        uint32_t *words_out, uint64_t *t0_out) {
    struct esp_sdr_rx_span sp = { 0 };
    if (esp_sdr_rx_capture_span_at(rate, ESP_SDR_RX_SPAN_MAX, at_cyc,
                                   max_wait_us, NULL, NULL, &sp) != 0) { return -1; }
    if (sp.count < ESP_SDR_RX_SPAN_MAX) { return -1; }
    esp_sdr_rx_span_copy(&sp, 0U, ESP_SDR_RX_SPAN_MAX, words_out);
    if (t0_out) { *t0_out = sp.t0; }
    return 0;
}

static uint64_t advance_cyc(uint64_t base, uint64_t period, uint64_t lead_cyc) {
    const uint64_t now = sdr_cycles64() + lead_cyc;
    if (base >= now || period == 0ULL) { return base; }
    return base + ((now - base + period - 1ULL) / period) * period;
}

static void wait_until_near(uint64_t cap_at) {
    for (int w = 0; w < 30; ++w) {
        const int64_t rem = (int64_t)(cap_at - sdr_cycles64());
        if (rem <= 720000LL) { return; }
        int64_t ms = (rem - 480000LL) / 240000LL;
        if (ms < 1LL) { ms = 1LL; }
        if (ms > 10LL) { ms = 10LL; }
        vTaskDelay(pdMS_TO_TICKS((uint32_t)ms));
    }
}

static bool try_mib_confirm(nt_app_t *app, int32_t ppb, novsa_cell_t *cell, uint64_t *sf0_io) {
    const uint64_t fcyc = (uint64_t)((int64_t)NT_FRAME_CYC * (1000000000LL + ppb) / 1000000000LL);
    for (int m = 0; m < 4 && !cell->mib_ok; ++m) {
        const uint64_t target = advance_cyc(*sf0_io, fcyc, 480000ULL);
        wait_until_near(target - 12000ULL);
        uint64_t mt0 = 0ULL;
        if (capture_span(ESP_SDR_RATE_16MSPS, target - 12000ULL, NT_WAIT_US, app->span_words, &mt0) == 0) {
            const double sf0_pos = (double)((int64_t)target - (int64_t)mt0) / 15.0;
            if (novsa_decode_mib_16m(app->span_words, (int)ESP_SDR_RX_SPAN_MAX,
                                     &app->ns_ws->lte_ws, cell, sf0_pos) == 0) {
                *sf0_io = target;
                return true;
            }
        }
    }
    return cell->mib_ok;
}

static bool try_lock_at_ppb(nt_app_t *app, uint32_t f_khz, int gain, int32_t base_ppb,
                            float *max_pss_io, novsa_cell_t *cell_out,
                            uint64_t *sf0_cyc_out, int32_t *ppb_out) {
    (void)esp_sdr_set_freq_corr_ppb(base_ppb);
    (void)esp_sdr_set_freq_khz(f_khz);
    vTaskDelay(pdMS_TO_TICKS(2));
    const int32_t res0 = esp_sdr_get_lo_residual_hz();
    for (int t = 0; t < 8; ++t) {
        uint64_t t0 = 0ULL;
        if (capture_span(ESP_SDR_RATE_16MSPS, 0ULL, 0U, app->span_words, &t0) != 0) { continue; }
        if (novsa_sync_16m(app->span_words, (int)ESP_SDR_RX_SPAN_MAX,
                           &app->ns_ws->lte_ws, cell_out) != 0) {
            if (cell_out->pss_metric > *max_pss_io) { *max_pss_io = cell_out->pss_metric; }
            vTaskDelay(pdMS_TO_TICKS(2));
            continue;
        }
        int64_t sf_off = llround(cell_out->sf_start_16m * 15.0);
        if (cell_out->sf_idx == 5) { sf_off += 1200000LL; }
        uint64_t sf0_cyc = (uint64_t)((int64_t)t0 + sf_off);
        const int32_t ppb = base_ppb -
            (int32_t)lroundf((cell_out->cfo_hz + (float)res0) * 1e6f / (float)f_khz);
        (void)esp_sdr_set_freq_corr_ppb(ppb);
        (void)esp_sdr_set_freq_khz(f_khz);
        vTaskDelay(pdMS_TO_TICKS(2));
        cell_out->cfo_hz = -(float)esp_sdr_get_lo_residual_hz();
        if (try_mib_confirm(app, ppb, cell_out, &sf0_cyc)) {
            app->seed_ppb = ppb;
            sdr_console_printf("[NOTOMO] LOCK f=%lu g=%d pci=%d nprb=%d ports=%d tdd=%d base=%ld ppb=%ld\n",
                               (unsigned long)f_khz, gain, cell_out->pci, cell_out->nprb,
                               cell_out->ports, cell_out->tdd ? 1 : 0, (long)base_ppb, (long)ppb);
            *sf0_cyc_out = sf0_cyc; *ppb_out = ppb;
            return true;
        }
        (void)esp_sdr_set_freq_corr_ppb(base_ppb);
        (void)esp_sdr_set_freq_khz(f_khz);
        vTaskDelay(pdMS_TO_TICKS(2));
    }
    return false;
}

static bool lock_lte(nt_app_t *app, uint32_t f_khz, novsa_cell_t *cell_out,
                     uint64_t *sf0_cyc_out, int32_t *ppb_out) {
    const int32_t bases[6] = { app->seed_ppb, -6000, 0, -12000, 6000, 12000 };
    (void)esp_sdr_set_freq_corr_ppb(app->seed_ppb);
    const int gain = lock_gain(f_khz, ESP_SDR_RX_LPF_AUTO, ESP_SDR_RATE_16MSPS);
    float max_pss = 0.0f;
    for (int bi = 0; bi < 6; ++bi) {
        bool seen = false;
        for (int j = 0; j < bi; ++j) {
            if (bases[j] == bases[bi]) { seen = true; }
        }
        if (seen) { continue; }
        if (try_lock_at_ppb(app, f_khz, gain, bases[bi], &max_pss,
                            cell_out, sf0_cyc_out, ppb_out)) {
            return true;
        }
    }
    sdr_console_printf("[NOTOMO] NO_LOCK f=%lu g=%d max_pss=%.3f\n",
                       (unsigned long)f_khz, gain, (double)max_pss);
    return false;
}

static bool prelock_band(nt_app_t *app, uint32_t f_khz, const novsa_cell_t *cell,
                         uint64_t *sf0_io, uint64_t fcyc, float *cfo_out, int *gain_out) {
    int gain = lock_gain(f_khz, 12, ESP_SDR_RATE_40MSPS);
    vTaskDelay(pdMS_TO_TICKS(8));
    const uint64_t lead_cyc = (uint64_t)NT_SPAN_LEAD_US * 240ULL;
    for (int try_i = 0; try_i < 4; ++try_i) {
        const uint64_t target = advance_cyc(*sf0_io, fcyc, 720000ULL);
        wait_until_near(target - lead_cyc);
        uint64_t t0 = 0ULL;
        if (capture_span(ESP_SDR_RATE_40MSPS, target - lead_cyc, NT_WAIT_US,
                         app->span_words, &t0) != 0) { continue; }
        const double lead_40m = (double)((int64_t)target - (int64_t)t0) / 6.0;
        novsa_unpack_words(app->span_words, (int)ESP_SDR_RX_SPAN_MAX, app->span_iq40);
        novsa_cell_t adj = *cell;
        adj.cfo_hz = -(float)esp_sdr_get_lo_residual_hz();
        double sym0 = 0.0;
        float cfo = 0.0f, sinr = 0.0f;
        if (noscatter_prelock_40m(app->ns_ws, app->span_iq40, (int)ESP_SDR_RX_SPAN_MAX,
                                  &adj, lead_40m, &sym0, &cfo, &sinr) == 0) {
            *sf0_io = (uint64_t)((int64_t)t0 + llround(sym0 * 6.0));
            *cfo_out = cfo; *gain_out = gain;
            sdr_console_printf("[NOTOMO] PRELOCK f=%lu g=%d sinr=%.2f cfo=%.1f\n",
                               (unsigned long)f_khz, gain, (double)sinr, (double)cfo);
            return true;
        }
        if (try_i == 1) {
            gain = lock_gain(f_khz, 12, ESP_SDR_RATE_40MSPS);
            vTaskDelay(pdMS_TO_TICKS(8));
        }
    }
    *gain_out = gain;
    return false;
}

static void record_band_into_scene(nt_app_t *app, const novsa_cell_t *cell,
                                   const noscatter_band_res_t *res, int idx) {
    notomo_band_in_t *b = &app->scene->bands[idx];
    const int n_crs = (2 * cell->nprb <= NOTOMO_MAX_CRS) ? (2 * cell->nprb) : NOTOMO_MAX_CRS;
    const int sh0 = noscatter_crs_shift(0, 0, cell->pci);
    memset(b, 0, sizeof(*b));
    b->carrier_hz = (double)res->carrier_khz * 1000.0;
    b->pci = res->pci;
    b->sinr_db = (double)res->sinr_db;
    b->n_crs = n_crs;
    for (int m = 0; m < n_crs; ++m) {
        b->df_hz[m] = noscatter_crs_sc_hz(6 * m + sh0, cell->nprb);
        b->h_re[m] = (double)app->ns_ws->h_avg_re[m];
        b->h_im[m] = (double)app->ns_ws->h_avg_im[m];
    }
    for (int k = 0; k < res->sr.n_taps_relax && k < NOTOMO_MAX_TAPS; ++k) {
        b->in_taps[k].tau_ns = (double)res->sr.relax_taps[k].tau_ns;
        b->in_taps[k].rel_db = (double)res->sr.relax_taps[k].rel_db;
        b->n_in_taps = k + 1;
    }
    if (res->dd.xport_det) {
        b->in_dop[0].delay_ns = (double)res->dd.xport_ns;
        b->in_dop[0].hz = (double)res->dd.xport_hz;
        b->in_dop[0].snr_db = (double)res->dd.xport_snr_db;
        b->n_in_dop = 1;
    } else if (res->dd.dyn_ratio_det) {
        b->in_dop[0].delay_ns = (double)res->dd.dyn_ratio_ns;
        b->in_dop[0].hz = (double)res->dd.dyn_ratio_hz;
        b->in_dop[0].snr_db = (double)res->dd.dyn_ratio_snr_db;
        b->n_in_dop = 1;
    }
}

static void stream_frames(nt_app_t *app, const novsa_cell_t *cell, uint64_t sf0_cyc,
                          uint64_t fcyc, float cfo, int *n_cap_out, int *n_ok_out,
                          float *cap_ms_out, float *dsp_avg_out, float *dsp_max_out) {
    const uint64_t lead_cyc = (uint64_t)NT_BURST_LEAD_US * 240ULL;
    const uint64_t start_sf0 = advance_cyc(sf0_cyc, fcyc, 960000ULL);
    uint64_t t_rec0 = 0ULL, t_rec1 = 0ULL;
    int n_cap = 0, n_ok = 0;
    double track_off = 0.0, dsp_sum = 0.0;
    float dsp_max = 0.0f;
    for (int k = 0; k < NT_N_FRAMES; ++k) {
        const uint64_t target = start_sf0 + (uint64_t)k * fcyc;
        const uint64_t cap_at = target - lead_cyc;
        if (cap_at <= sdr_cycles64() + 18000ULL) { vTaskDelay(pdMS_TO_TICKS(1)); continue; }
        wait_until_near(cap_at);
        struct esp_sdr_rx_burst b = { 0 };
        uint64_t t0 = 0ULL;
        if (esp_sdr_rx_capture_at(ESP_SDR_RATE_40MSPS, NOSCATTER_BURST_LEN, &b,
                                  cap_at, NT_WAIT_US, &t0) != 0 ||
            !b.words || b.count < NOSCATTER_BURST_LEN) { continue; }
        if (n_cap == 0) { t_rec0 = t0; }
        t_rec1 = t0; n_cap++;
        novsa_unpack_words(b.words, NOSCATTER_BURST_LEN, app->span_iq40);
        const double lead_40m = (double)((int64_t)target - (int64_t)t0) / 6.0 + track_off;
        double nudge = 0.0;
        const uint64_t d0 = sdr_cycles64();
        const int rc = noscatter_ingest_stream_frame(app->ns_ws, k, app->span_iq40,
                                                     NOSCATTER_BURST_LEN, cell,
                                                     lead_40m, cfo, &nudge);
        const float dms = (float)((double)(sdr_cycles64() - d0) / 240000.0);
        if (dms > dsp_max) { dsp_max = dms; }
        dsp_sum += (double)dms;
        if (rc == 0) {
            n_ok++;
            if (nudge > 40.0) { nudge = 40.0; }
            if (nudge < -40.0) { nudge = -40.0; }
            track_off += 0.25 * nudge;
            if (track_off > 300.0) { track_off = 300.0; }
            if (track_off < -300.0) { track_off = -300.0; }
        }
    }
    *n_cap_out = n_cap; *n_ok_out = n_ok;
    *cap_ms_out = (n_cap > 1) ? (float)((double)(t_rec1 - t_rec0) / 240000.0) : 0.0f;
    *dsp_avg_out = (n_cap > 0) ? (float)(dsp_sum / (double)n_cap) : 0.0f;
    *dsp_max_out = dsp_max;
}

static bool sweep_band(nt_app_t *app, uint32_t f_khz, int out_idx) {
    novsa_cell_t cell;
    uint64_t sf0_cyc = 0ULL;
    int32_t ppb = 0;
    float cfo = 0.0f, cap_ms = 0.0f, dsp_avg = 0.0f, dsp_max = 0.0f;
    int gain = 0, n_cap = 0, n_ok = 0;
    if (!lock_lte(app, f_khz, &cell, &sf0_cyc, &ppb)) { return false; }
    const uint64_t fcyc = (uint64_t)((int64_t)NT_FRAME_CYC * (1000000000LL + ppb) / 1000000000LL);
    if (!prelock_band(app, f_khz, &cell, &sf0_cyc, fcyc, &cfo, &gain)) {
        sdr_console_printf("[NOTOMO] PRELOCK_FAIL f=%lu\n", (unsigned long)f_khz);
        return false;
    }
    noscatter_band_reset(app->ns_ws);
    stream_frames(app, &cell, sf0_cyc, fcyc, cfo, &n_cap, &n_ok, &cap_ms, &dsp_avg, &dsp_max);
    vTaskDelay(pdMS_TO_TICKS(2));
    noscatter_band_res_t res;
    memset(&res, 0, sizeof(res));
    res.carrier_khz = f_khz; res.pci = cell.pci; res.nprb = cell.nprb;
    res.ports = (cell.ports >= 2) ? 2 : 1; res.tdd = cell.tdd;
    res.n_frames = NT_N_FRAMES; res.gain = gain; res.corr_ppb = ppb;
    res.cap_ms = cap_ms; res.dsp_ms_avg = dsp_avg; res.dsp_ms_max = dsp_max;
    if (noscatter_align_frames(app->ns_ws, &cell, NT_N_FRAMES, &res) != 0) {
        sdr_console_printf("[NOTOMO] ANALYZE_FAIL f=%lu cap=%d ok=%d\n",
                           (unsigned long)f_khz, n_cap, n_ok);
        return false;
    }
    vTaskDelay(pdMS_TO_TICKS(2));
    noscatter_run_sr(app->ns_ws, &cell, &res.sr);
    vTaskDelay(pdMS_TO_TICKS(2));
    noscatter_run_dd(app->ns_ws, &cell, NT_N_FRAMES, 0.010, &res);
    res.ok = true;
    record_band_into_scene(app, &cell, &res, out_idx);
    sdr_console_printf("[NOTOMO] BAND_OK f=%lu pci=%d cap=%d ok=%d valid=%d sinr=%.2f taps=%d\n",
                       (unsigned long)f_khz, cell.pci, n_cap, n_ok, res.n_valid,
                       (double)res.sinr_db, res.sr.n_taps_relax);
    if (noscatter_format_band_json(&res, app->band_json, (int)NT_JSON_SZ) >= 0) {
        if (out_idx > 0) {
            jcat_buf(app->bands_raw_json, NT_FULL_JSON_SZ, &app->bands_raw_pos, ",");
        }
        jcat_buf(app->bands_raw_json, NT_FULL_JSON_SZ, &app->bands_raw_pos, app->band_json);
    }
    return true;
}

#if defined(SDR_BOARD_WATCHER) && SDR_BOARD_WATCHER
static void finish_watcher_report(nt_app_t *app, int nb, int rc, const notomo_report_t *rep,
                                  uint32_t seq, char *sum, size_t sum_cap) {
    char eta_s[24] = "null";
    if (rc == NOTOMO_OK && isfinite(rep->eta_coh)) {
        (void)snprintf(eta_s, sizeof(eta_s), "%.4f", rep->eta_coh);
    }
    if (rc == NOTOMO_OK) {
        (void)snprintf(sum, sum_cap,
                       "{\"app\":\"notomo_fw\",\"v\":\"" NOTOMO_VERSION "\",\"seq\":%lu,"
                       "\"ok\":true,\"bands\":%d,\"pci\":%d,\"eta_coh\":%s,"
                       "\"coherent_locked\":%s,\"clusters\":%d,\"vel\":%d,\"reason\":\"done\"}",
                       (unsigned long)seq, nb, rep->common_pci, eta_s,
                       rep->coherent_locked ? "true" : "false", rep->n_clusters, rep->n_vel);
    } else {
        (void)snprintf(app->json, NT_JSON_SZ,
                       "{\"app\":\"notomo_fw\",\"v\":\"" NOTOMO_VERSION "\",\"ok\":false,\"bands\":%d}",
                       nb);
        (void)snprintf(sum, sum_cap,
                       "{\"app\":\"notomo_fw\",\"v\":\"" NOTOMO_VERSION "\",\"seq\":%lu,"
                       "\"ok\":false,\"bands\":%d,\"reason\":\"analyze_fail\"}",
                       (unsigned long)seq, nb);
    }
    app->full_pos = 0U;
    app->full_json[0] = '\0';
    char hdr[96];
    (void)snprintf(hdr, sizeof(hdr),
                   "{\"app\":\"notomo_fw\",\"v\":\"" NOTOMO_VERSION "\",\"seq\":%lu,\"tomo\":",
                   (unsigned long)seq);
    jcat_buf(app->full_json, NT_FULL_JSON_SZ, &app->full_pos, hdr);
    jcat_buf(app->full_json, NT_FULL_JSON_SZ, &app->full_pos, app->json);
    jcat_buf(app->full_json, NT_FULL_JSON_SZ, &app->full_pos, ",\"bands_raw\":[");
    jcat_buf(app->full_json, NT_FULL_JSON_SZ, &app->full_pos, app->bands_raw_json);
    jcat_buf(app->full_json, NT_FULL_JSON_SZ, &app->full_pos, "]}\n");
}
#endif

#if defined(SDR_ENABLE_TX) && SDR_ENABLE_TX
#include <errno.h>
#include <esp_sdr/esp_sdr_tx.h>
#include "softsim_gate.h"
#include "notomo_ta_anchor.h"

static int sdr_tx_set_gain_gated(const softsim_gate_t *gate, int gain) __attribute__((used));
static int sdr_tx_set_gain_gated(const softsim_gate_t *gate, int gain)
{
    const int rc = softsim_gate_require_tx(gate);
    if (rc != 0) return rc;
    return esp_sdr_tx_set_gain(gain);
}

static void sdr_tx_banner(void)
{
    softsim_gate_t gate = {0};
    const int rc = sdr_tx_set_gain_gated(&gate, 0);
    printf("[SDR-TX] SoftSIM-gated RX/TX variant enabled (unarmed rc=%d; load 130-hex TLV to arm)\n", rc);
}
#endif

void app_main(void) {
#if defined(SDR_ENABLE_TX) && SDR_ENABLE_TX
    sdr_tx_banner();
#endif

#if defined(SDR_BOARD_WATCHER) && SDR_BOARD_WATCHER
    wt_ctx_t trial;
    char sum[256];
    if (!watcher_trial_preflight(&trial)) { return; }
#else
    const esp_err_t ne = nvs_flash_init();
    if (ne == ESP_ERR_NVS_NO_FREE_PAGES || ne == ESP_ERR_NVS_NEW_VERSION_FOUND) {
        (void)nvs_flash_erase(); (void)nvs_flash_init();
    }
#endif
    sdr_os_init();
    if (esp_sdr_init() != 0) {
#if defined(SDR_BOARD_WATCHER) && SDR_BOARD_WATCHER
        (void)snprintf(sum, sizeof(sum),
                       "{\"app\":\"notomo_fw\",\"v\":\"" NOTOMO_VERSION "\",\"seq\":%lu,\"ok\":false,\"reason\":\"sdr_init\"}",
                       (unsigned long)trial.seq);
        watcher_trial_finish(&trial, "notomo_fw", "notomo", NULL, sum);
#endif
        return;
    }
    nt_app_t app;
    if (!alloc_app(&app)) {
        free_app(&app);
#if defined(SDR_BOARD_WATCHER) && SDR_BOARD_WATCHER
        (void)snprintf(sum, sizeof(sum), "{\"app\":\"notomo_fw\",\"v\":\"" NOTOMO_VERSION "\",\"seq\":%lu,\"ok\":false,\"reason\":\"oom\"}", (unsigned long)trial.seq);
        watcher_trial_finish(&trial, "notomo_fw", "notomo", NULL, sum);
#endif
        return;
    }
    noscatter_ws_init(app.ns_ws);
    app.scene->tx_az_deg = 35.0; app.scene->tx_dist_m = 420.0; app.scene->grid_half_span_m = 80.0;
    sdr_console_printf("[NOTOMO] v%s receive-only multi-band coherent tomograph ready\n", NOTOMO_VERSION);
    int nb = 0;
    for (int i = 0; i < 4; ++i) {
#if defined(SDR_BOARD_WATCHER) && SDR_BOARD_WATCHER
        if (watcher_trial_deadline_reached(&trial)) { break; }
#endif
        if (sweep_band(&app, g_bands[i], nb)) { nb += 1; }
        vTaskDelay(pdMS_TO_TICKS(50));
    }
    app.scene->n_bands = nb;
    notomo_report_t rep; memset(&rep, 0, sizeof(rep));
    size_t jlen = 0U;
    vTaskDelay(pdMS_TO_TICKS(5));
    const uint64_t an0 = sdr_cycles64();
    int rc = notomo_analyze_scene(app.scene, app.nt_ws, &rep);
    const double analyze_ms = (double)(sdr_cycles64() - an0) / 240000.0;
    vTaskDelay(pdMS_TO_TICKS(5));
    if (rc == NOTOMO_OK) { rc = notomo_format_json(&rep, app.json, NT_JSON_SZ, &jlen); }
    if (rc == NOTOMO_OK) { sdr_console_printf("NOTOMO_JSON=%s\n", app.json); }
    sdr_console_printf("[NOTOMO] DONE bands=%d rc=%d analyze_ms=%.2f\n", nb, rc, analyze_ms);
#if defined(SDR_BOARD_WATCHER) && SDR_BOARD_WATCHER
    finish_watcher_report(&app, nb, rc, &rep, trial.seq, sum, sizeof(sum));
    watcher_trial_finish(&trial, "notomo_fw", "notomo", app.full_json, sum);
#endif
    free_app(&app);
}
