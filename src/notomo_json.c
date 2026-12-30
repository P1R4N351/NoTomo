/* SPDX-License-Identifier: AGPL-3.0-or-later */
#include "notomo.h"

#include <math.h>
#include <stdarg.h>
#include <stdio.h>
#include <string.h>

static int find_dominant_pci(const notomo_scene_t *scene, int *out_pci, int *band_idx, int *out_n) {
    int best_pci = -1, best_cnt = 0;
    for (int i = 0; i < scene->n_bands; ++i) {
        int pci = scene->bands[i].pci, cnt = 0;
        if (pci < 0 || scene->bands[i].carrier_hz <= 0.0) { continue; }
        for (int j = 0; j < scene->n_bands; ++j) {
            if (scene->bands[j].pci == pci && scene->bands[j].carrier_hz > 0.0) { cnt += 1; }
        }
        if (cnt > best_cnt) { best_cnt = cnt; best_pci = pci; }
    }
    if (best_cnt < 2) {
        return NOTOMO_ERR_PCI;
    }
    *out_pci = best_pci;
    *out_n = 0;
    for (int i = 0; i < scene->n_bands && *out_n < NOTOMO_MAX_BANDS; ++i) {
        if (scene->bands[i].pci == best_pci && scene->bands[i].carrier_hz > 0.0) {
            band_idx[*out_n] = i;
            *out_n += 1;
        }
    }
    return NOTOMO_OK;
}

int notomo_analyze_scene(const notomo_scene_t *scene,
                         notomo_ws_t *ws,
                         notomo_report_t *out) {
    int band_idx[NOTOMO_MAX_BANDS];
    int n_use = 0, common_pci = -1, any_crs = 0;
    double fmin = 1.0e30, fmax = 0.0;
    if (scene == NULL || ws == NULL || out == NULL) {
        return NOTOMO_ERR_ARG;
    }
    if (scene->n_bands < 2 || scene->n_bands > NOTOMO_MAX_BANDS) {
        return NOTOMO_ERR_PCI;
    }
    memset(out, 0, sizeof(*out));
    if (find_dominant_pci(scene, &common_pci, band_idx, &n_use) != NOTOMO_OK) {
        return NOTOMO_ERR_PCI;
    }
    for (int u = 0; u < n_use; ++u) {
        double f = scene->bands[band_idx[u]].carrier_hz;
        if (f < fmin) { fmin = f; }
        if (f > fmax) { fmax = f; }
        if (scene->bands[band_idx[u]].n_crs >= 4) { any_crs += 1; }
    }
    out->common_pci = common_pci;
    out->n_bands_used = n_use;
    out->f_min_hz = fmin;
    out->f_max_hz = fmax;
    out->f_ref_hz = 0.5 * (fmin + fmax);
    out->span_mhz = (fmax - fmin) * 1.0e-6;
    out->rayleigh_single_ns = 1.0e9 / 18.0e6;
    out->rayleigh_virt_ns = 1.0e9 / ((fmax - fmin) + 18.0e6);
    if (any_crs >= 2) {
        if (notomo_prepare_residuals(scene, band_idx, n_use, ws, out) == NOTOMO_OK) {
            out->eta_coh = notomo_lobo_coherence(scene, band_idx, n_use, out->f_ref_hz, ws);
            out->coherent_locked = (out->eta_coh >= NOTOMO_COH_MIN_ETA) ? 1 : 0;
            (void)notomo_synth_multiband(scene, band_idx, n_use, out->f_ref_hz,
                                         out->coherent_locked, ws, out->synth, &out->n_synth);
        }
    }
    (void)notomo_fuse_band_taps(scene, band_idx, n_use, out->f_ref_hz,
                                out->clusters, &out->n_clusters);
    (void)notomo_fuse_doppler(scene, band_idx, n_use, out->vel, &out->n_vel);
    (void)notomo_backproject_grid(out->clusters, out->n_clusters,
                                  out->synth, out->n_synth,
                                  scene->tx_az_deg, scene->tx_dist_m,
                                  (scene->grid_half_span_m > 1.0) ? scene->grid_half_span_m : 80.0,
                                  &out->grid);
    out->ok = 1;
    return NOTOMO_OK;
}

static int japp(char *buf, size_t cap, size_t *pos, const char *fmt, ...) {
    va_list ap;
    int n = 0;
    if (*pos >= cap) { return NOTOMO_ERR_BUF; }
    va_start(ap, fmt);
    n = vsnprintf(&buf[*pos], cap - *pos, fmt, ap);
    va_end(ap);
    if (n < 0 || (size_t)n >= cap - *pos) { return NOTOMO_ERR_BUF; }
    *pos += (size_t)n;
    return NOTOMO_OK;
}

static int jnum(char *buf, size_t cap, size_t *pos, double val, const char *fmt) {
    if (!isfinite(val)) {
        return japp(buf, cap, pos, "null");
    }
    return japp(buf, cap, pos, fmt, val);
}

static int fmt_synth_and_clusters(const notomo_report_t *r, char *buf, size_t cap, size_t *pos) {
    if (japp(buf, cap, pos, ",\"synth\":[") != NOTOMO_OK) { return NOTOMO_ERR_BUF; }
    for (int i = 0; i < r->n_synth; ++i) {
        const notomo_synth_tap_t *t = &r->synth[i];
        if (i > 0 && japp(buf, cap, pos, ",") != NOTOMO_OK) { return NOTOMO_ERR_BUF; }
        if (japp(buf, cap, pos, "{\"tau_ns\":") != NOTOMO_OK ||
            jnum(buf, cap, pos, t->tau_ns, "%.3f") != NOTOMO_OK ||
            japp(buf, cap, pos, ",\"excess_m\":") != NOTOMO_OK ||
            jnum(buf, cap, pos, t->excess_m, "%.3f") != NOTOMO_OK ||
            japp(buf, cap, pos, ",\"rel_db\":") != NOTOMO_OK ||
            jnum(buf, cap, pos, t->rel_db, "%.2f") != NOTOMO_OK ||
            japp(buf, cap, pos, ",\"gtd_gamma\":") != NOTOMO_OK ||
            jnum(buf, cap, pos, t->gtd_gamma, "%.3f") != NOTOMO_OK ||
            japp(buf, cap, pos, ",\"gtd_r2\":") != NOTOMO_OK ||
            jnum(buf, cap, pos, t->gtd_r2, "%.3f") != NOTOMO_OK ||
            japp(buf, cap, pos, ",\"gtd_class\":\"%s\",\"bands\":%d}",
                 notomo_gtd_name(t->gtd_class), t->bands_active) != NOTOMO_OK) {
            return NOTOMO_ERR_BUF;
        }
    }
    if (japp(buf, cap, pos, "],\"clusters\":[") != NOTOMO_OK) { return NOTOMO_ERR_BUF; }
    for (int i = 0; i < r->n_clusters; ++i) {
        const notomo_cluster_t *c = &r->clusters[i];
        if (i > 0 && japp(buf, cap, pos, ",") != NOTOMO_OK) { return NOTOMO_ERR_BUF; }
        if (japp(buf, cap, pos, "{\"tau_ns\":") != NOTOMO_OK ||
            jnum(buf, cap, pos, c->tau_ns, "%.2f") != NOTOMO_OK ||
            japp(buf, cap, pos, ",\"tau_std_ns\":") != NOTOMO_OK ||
            jnum(buf, cap, pos, c->tau_std_ns, "%.2f") != NOTOMO_OK ||
            japp(buf, cap, pos, ",\"excess_m\":") != NOTOMO_OK ||
            jnum(buf, cap, pos, c->excess_m, "%.2f") != NOTOMO_OK ||
            japp(buf, cap, pos, ",\"rel_db\":") != NOTOMO_OK ||
            jnum(buf, cap, pos, c->rel_db, "%.2f") != NOTOMO_OK ||
            japp(buf, cap, pos, ",\"gtd_gamma\":") != NOTOMO_OK ||
            jnum(buf, cap, pos, c->gtd_gamma, "%.3f") != NOTOMO_OK ||
            japp(buf, cap, pos, ",\"gtd_class\":\"%s\",\"band_hits\":%d}",
                 notomo_gtd_name(c->gtd_class), c->band_hits) != NOTOMO_OK) {
            return NOTOMO_ERR_BUF;
        }
    }
    return japp(buf, cap, pos, "]");
}

int notomo_format_json(const notomo_report_t *r, char *buf, size_t cap, size_t *out_len) {
    size_t pos = 0u;
    if (r == NULL || buf == NULL || out_len == NULL || cap == 0u) { return NOTOMO_ERR_ARG; }
    if (japp(buf, cap, &pos, "{\"app\":\"notomo_fw\",\"v\":\"%s\",\"ok\":%s,\"pci\":%d,\"bands\":%d,"
             "\"span_mhz\":", NOTOMO_VERSION, r->ok ? "true" : "false", r->common_pci, r->n_bands_used) != NOTOMO_OK ||
        jnum(buf, cap, &pos, r->span_mhz, "%.2f") != NOTOMO_OK ||
        japp(buf, cap, &pos, ",\"rayleigh_single_ns\":") != NOTOMO_OK ||
        jnum(buf, cap, &pos, r->rayleigh_single_ns, "%.2f") != NOTOMO_OK ||
        japp(buf, cap, &pos, ",\"rayleigh_virt_ns\":") != NOTOMO_OK ||
        jnum(buf, cap, &pos, r->rayleigh_virt_ns, "%.3f") != NOTOMO_OK ||
        japp(buf, cap, &pos, ",\"eta_coh\":") != NOTOMO_OK ||
        jnum(buf, cap, &pos, r->eta_coh, "%.4f") != NOTOMO_OK ||
        japp(buf, cap, &pos, ",\"coherent_locked\":%s,\"mode\":\"%s\"",
             r->coherent_locked ? "true" : "false",
             r->coherent_locked ? "COHERENT_APERTURE" : "GROUP_PHASE_FREE") != NOTOMO_OK ||
        fmt_synth_and_clusters(r, buf, cap, &pos) != NOTOMO_OK ||
        japp(buf, cap, &pos, ",\"vel\":[") != NOTOMO_OK) { return NOTOMO_ERR_BUF; }
    for (int i = 0; i < r->n_vel; ++i) {
        const notomo_vel_target_t *v = &r->vel[i];
        if (i > 0 && japp(buf, cap, &pos, ",") != NOTOMO_OK) { return NOTOMO_ERR_BUF; }
        if (japp(buf, cap, &pos, "{\"delay_ns\":") != NOTOMO_OK ||
            jnum(buf, cap, &pos, v->delay_ns, "%.2f") != NOTOMO_OK ||
            japp(buf, cap, &pos, ",\"vel_mps\":") != NOTOMO_OK ||
            jnum(buf, cap, &pos, v->vel_mps, "%.4f") != NOTOMO_OK ||
            japp(buf, cap, &pos, ",\"vel_std_mps\":") != NOTOMO_OK ||
            jnum(buf, cap, &pos, v->vel_std_mps, "%.4f") != NOTOMO_OK ||
            japp(buf, cap, &pos, ",\"raw_hz_span\":") != NOTOMO_OK ||
            jnum(buf, cap, &pos, v->raw_hz_span, "%.3f") != NOTOMO_OK ||
            japp(buf, cap, &pos, ",\"band_hits\":%d,\"velocity_verified\":%s,\"is_fixed_hz_spur\":%s}",
                 v->band_hits, v->velocity_verified ? "true" : "false",
                 v->is_fixed_hz_spur ? "true" : "false") != NOTOMO_OK) { return NOTOMO_ERR_BUF; }
    }
    if (japp(buf, cap, &pos, "],\"grid\":{\"peak_x_m\":") != NOTOMO_OK ||
        jnum(buf, cap, &pos, r->grid.peak_x_m, "%.2f") != NOTOMO_OK ||
        japp(buf, cap, &pos, ",\"peak_y_m\":") != NOTOMO_OK ||
        jnum(buf, cap, &pos, r->grid.peak_y_m, "%.2f") != NOTOMO_OK ||
        japp(buf, cap, &pos, ",\"dyn_range_db\":") != NOTOMO_OK ||
        jnum(buf, cap, &pos, r->grid.dyn_range_db, "%.2f") != NOTOMO_OK ||
        japp(buf, cap, &pos, "}}") != NOTOMO_OK) { return NOTOMO_ERR_BUF; }
    *out_len = pos;
    return NOTOMO_OK;
}
