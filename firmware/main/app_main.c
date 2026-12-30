/* SPDX-License-Identifier: AGPL-3.0-or-later */
/* NoTomo v0.1.0: Receive-only multi-band coherent-aperture, GTD diffraction
 * exponent (gamma), and 2D bistatic ellipsoid cellular tomograph for ESP32-S3. */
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

#define NT_FRAME_CYC    2400000ULL
#define NT_SPAN_LEAD_US 50U
#define NT_JSON_SZ      8192U

static const uint32_t g_bands[4] = { 2120000U, 1937500U, 2605000U, 2650000U };

typedef struct {
    noscatter_ws_t *ns_ws;
    notomo_scene_t *scene;
    notomo_ws_t    *nt_ws;
    uint32_t       *span_words;
    int16_t        *span_iq40;
    char           *json;
} nt_app_t;

static void *psram_calloc(size_t n, size_t sz) {
    void *p = heap_caps_calloc(n, sz, MALLOC_CAP_SPIRAM | MALLOC_CAP_8BIT);
    if (!p) { p = heap_caps_calloc(n, sz, MALLOC_CAP_8BIT); }
    return p;
}

static bool capture_span(enum esp_sdr_rate rate, uint64_t at_cyc, uint32_t max_wait_us,
                         uint32_t *words_out, uint64_t *t0_out) {
    struct esp_sdr_rx_span sp = { 0 };
    if (esp_sdr_rx_capture_span_at(rate, ESP_SDR_RX_SPAN_MAX, at_cyc,
                                   max_wait_us, NULL, NULL, &sp) != 0) {
        return false;
    }
    if (sp.count < ESP_SDR_RX_SPAN_MAX) { return false; }
    esp_sdr_rx_span_copy(&sp, 0U, ESP_SDR_RX_SPAN_MAX, words_out);
    if (t0_out) { *t0_out = sp.t0; }
    return true;
}

static void record_band_into_scene(nt_app_t *app, const novsa_cell_t *cell,
                                   const noscatter_band_res_t *res, int idx) {
    notomo_band_in_t *b = &app->scene->bands[idx];
    const int n_crs = (2 * cell->nprb <= NOTOMO_MAX_CRS) ? (2 * cell->nprb) : NOTOMO_MAX_CRS;
    memset(b, 0, sizeof(*b));
    b->carrier_hz = (double)res->carrier_khz * 1000.0;
    b->pci = res->pci;
    b->sinr_db = (double)res->sinr_db;
    b->n_crs = n_crs;
    for (int m = 0; m < n_crs; ++m) {
        b->df_hz[m] = noscatter_crs_sc_hz(m, cell->nprb);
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
    }
}

static bool sweep_band(nt_app_t *app, uint32_t f_khz, int out_idx) {
    novsa_cell_t cell;
    double sym0 = 0.0;
    float cfo = 0.0f, sinr = 0.0f;
    uint64_t t0 = 0ULL;
    memset(&cell, 0, sizeof(cell));
    (void)esp_sdr_rx_set_lpf(0);
    (void)esp_sdr_set_freq_khz(f_khz);
    (void)esp_sdr_rx_set_gain(48);
    if (!capture_span(ESP_SDR_RATE_40MSPS, 0ULL, 6000U, app->span_words, &t0)) { return false; }
    for (size_t i = 0U; i < ESP_SDR_RX_SPAN_MAX; ++i) {
        app->span_iq40[2U * i] = esp_sdr_rx_i(app->span_words[i]);
        app->span_iq40[2U * i + 1U] = esp_sdr_rx_q(app->span_words[i]);
    }
    noscatter_band_reset(app->ns_ws);
    if (noscatter_prelock_40m(app->ns_ws, app->span_iq40, (int)ESP_SDR_RX_SPAN_MAX,
                              &cell, 0.0, &sym0, &cfo, &sinr) != 0) {
        return false;
    }
    noscatter_band_res_t res;
    memset(&res, 0, sizeof(res));
    res.carrier_khz = f_khz; res.pci = cell.pci; res.nprb = cell.nprb;
    res.ports = (cell.ports >= 2) ? 2 : 1; res.tdd = cell.tdd; res.n_frames = 128;
    for (int f = 0; f < 128; ++f) {
        uint64_t at = t0 + (uint64_t)(f + 1) * NT_FRAME_CYC;
        double nudge = 0.0;
        if (!capture_span(ESP_SDR_RATE_40MSPS, at, 6000U, app->span_words, NULL)) { continue; }
        for (size_t i = 0U; i < ESP_SDR_RX_SPAN_MAX; ++i) {
            app->span_iq40[2U * i] = esp_sdr_rx_i(app->span_words[i]);
            app->span_iq40[2U * i + 1U] = esp_sdr_rx_q(app->span_words[i]);
        }
        (void)noscatter_ingest_stream_frame(app->ns_ws, f, app->span_iq40,
                                            (int)ESP_SDR_RX_SPAN_MAX, &cell,
                                            (double)NT_SPAN_LEAD_US, cfo, &nudge);
    }
    if (noscatter_align_frames(app->ns_ws, &cell, 128, &res) != 0) { return false; }
    noscatter_run_sr(app->ns_ws, &cell, &res.sr);
    noscatter_run_dd(app->ns_ws, &cell, 128, 0.010, &res);
    record_band_into_scene(app, &cell, &res, out_idx);
    return true;
}

void app_main(void) {
#if defined(SDR_BOARD_WATCHER) && SDR_BOARD_WATCHER
    wt_ctx_t trial;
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
        watcher_trial_finish(&trial, "notomo_fw", "notomo", NULL,
                             "{\"app\":\"notomo_fw\",\"v\":\"" NOTOMO_VERSION "\",\"ok\":false,\"reason\":\"sdr_init\"}");
#endif
        return;
    }
    nt_app_t app;
    memset(&app, 0, sizeof(app));
    app.ns_ws = (noscatter_ws_t *)psram_calloc(1U, sizeof(*app.ns_ws));
    app.scene = (notomo_scene_t *)psram_calloc(1U, sizeof(*app.scene));
    app.nt_ws = (notomo_ws_t *)psram_calloc(1U, sizeof(*app.nt_ws));
    app.span_words = (uint32_t *)psram_calloc(ESP_SDR_RX_SPAN_MAX, sizeof(uint32_t));
    app.span_iq40 = (int16_t *)psram_calloc(ESP_SDR_RX_SPAN_MAX * 2U, sizeof(int16_t));
    app.json = (char *)psram_calloc(NT_JSON_SZ, sizeof(char));
    if (!app.ns_ws || !app.scene || !app.nt_ws || !app.span_words || !app.span_iq40 || !app.json) {
        free(app.ns_ws); free(app.scene); free(app.nt_ws); free(app.span_words); free(app.span_iq40); free(app.json);
        return;
    }
    noscatter_ws_init(app.ns_ws);
    app.scene->tx_az_deg = 35.0; app.scene->tx_dist_m = 420.0; app.scene->grid_half_span_m = 80.0;
    int nb = 0;
    for (int i = 0; i < 4; ++i) {
#if defined(SDR_BOARD_WATCHER) && SDR_BOARD_WATCHER
        if (watcher_trial_deadline_reached(&trial)) { break; }
#endif
        if (sweep_band(&app, g_bands[i], nb)) { nb += 1; }
    }
    app.scene->n_bands = nb;
    notomo_report_t rep;
    size_t jlen = 0u;
    if (notomo_analyze_scene(app.scene, app.nt_ws, &rep) == NOTOMO_OK &&
        notomo_format_json(&rep, app.json, NT_JSON_SZ, &jlen) == NOTOMO_OK) {
        sdr_console_printf("NOTOMO_JSON=%s\n", app.json);
    } else {
        (void)snprintf(app.json, NT_JSON_SZ, "{\"app\":\"notomo_fw\",\"v\":\"" NOTOMO_VERSION "\",\"ok\":false,\"bands\":%d}", nb);
    }
#if defined(SDR_BOARD_WATCHER) && SDR_BOARD_WATCHER
    watcher_trial_finish(&trial, "notomo_fw", "notomo", app.json, app.json);
#endif
    free(app.ns_ws); free(app.scene); free(app.nt_ws); free(app.span_words); free(app.span_iq40); free(app.json);
}
