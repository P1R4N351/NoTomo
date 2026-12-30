/* SPDX-License-Identifier: AGPL-3.0-or-later */
#include "notomo.h"

#include <math.h>
#include <string.h>

int notomo_gtd_classify(double gamma) {
    if (!isfinite(gamma)) { return NOTOMO_GTD_UNKNOWN; }
    if (gamma < -0.25) { return NOTOMO_GTD_EDGE; }
    if (gamma <= 0.25) { return NOTOMO_GTD_SPECULAR; }
    if (gamma <= 0.75) { return NOTOMO_GTD_CURVED; }
    return NOTOMO_GTD_CORNER;
}

const char *notomo_gtd_name(int cls) {
    if (cls == NOTOMO_GTD_EDGE)     { return "EDGE_DIFFRACTION"; }
    if (cls == NOTOMO_GTD_SPECULAR) { return "SPECULAR_WALL"; }
    if (cls == NOTOMO_GTD_CURVED)   { return "CURVED_SURFACE"; }
    if (cls == NOTOMO_GTD_CORNER)   { return "CORNER_TRIHEDRAL"; }
    return "UNKNOWN";
}

void notomo_fit_gtd_linear(const double *f_hz,
                           const double *amp,
                           const double *w,
                           int n,
                           double f_ref_hz,
                           double *out_gamma,
                           double *out_r2) {
    double fmin = 1.0e30, fmax = 0.0, sw = 0.0, sx = 0.0, sy = 0.0;
    double sxx = 0.0, sxy = 0.0, syy = 0.0, xm = 0.0, ym = 0.0, g = 0.0, r2 = 0.0;
    *out_gamma = 0.0;
    *out_r2 = 0.0;
    if (n < 2 || f_ref_hz <= 0.0) { return; }
    for (int i = 0; i < n; ++i) {
        if (f_hz[i] > 0.0 && amp[i] > 1.0e-12 && w[i] > 0.0) {
            double x = log(f_hz[i] / f_ref_hz), y = log(amp[i]);
            if (f_hz[i] < fmin) { fmin = f_hz[i]; }
            if (f_hz[i] > fmax) { fmax = f_hz[i]; }
            sw += w[i]; sx += w[i] * x; sy += w[i] * y;
        }
    }
    if (sw <= 0.0 || (fmax - fmin) < 150.0e6) { return; }
    xm = sx / sw; ym = sy / sw;
    for (int i = 0; i < n; ++i) {
        if (f_hz[i] > 0.0 && amp[i] > 1.0e-12 && w[i] > 0.0) {
            double dx = log(f_hz[i] / f_ref_hz) - xm;
            double dy = log(amp[i]) - ym;
            sxx += w[i] * dx * dx; sxy += w[i] * dx * dy; syy += w[i] * dy * dy;
        }
    }
    if (sxx <= 1.0e-12) { return; }
    g = sxy / sxx;
    if (g > 2.0) { g = 2.0; }
    if (g < -2.0) { g = -2.0; }
    r2 = (syy > 1.0e-12) ? ((sxy * sxy) / (sxx * syy)) : 1.0;
    if (r2 > 1.0) { r2 = 1.0; }
    *out_gamma = g;
    *out_r2 = r2;
}

static double eval_coherent(const notomo_scene_t *scene,
                            const int *band_idx,
                            int n_use,
                            double f_ref_hz,
                            const notomo_ws_t *ws,
                            double tau_ns,
                            double *out_ar,
                            double *out_ai) {
    double sr = 0.0, si = 0.0, wtot = 0.0;
    double tau_s = tau_ns * 1.0e-9;
    for (int u = 0; u < n_use; ++u) {
        const notomo_band_in_t *b = NULL;
        double br = 0.0, bi = 0.0;
        if (ws->band_used[u] < 0.5) { continue; }
        b = &scene->bands[band_idx[u]];
        for (int m = 0; m < b->n_crs; ++m) {
            double ang = 2.0 * NOTOMO_PI * (b->carrier_hz + b->df_hz[m] - f_ref_hz) * tau_s;
            double c = cos(ang), s = sin(ang);
            br += ws->work_re[u][m] * c - ws->work_im[u][m] * s;
            bi += ws->work_re[u][m] * s + ws->work_im[u][m] * c;
        }
        sr += ws->weights[u] * br / (double)b->n_crs;
        si += ws->weights[u] * bi / (double)b->n_crs;
        wtot += ws->weights[u];
    }
    if (wtot <= 0.0) { *out_ar = 0.0; *out_ai = 0.0; return 0.0; }
    *out_ar = sr / wtot;
    *out_ai = si / wtot;
    return (*out_ar) * (*out_ar) + (*out_ai) * (*out_ai);
}

static double eval_incoherent(const notomo_scene_t *scene,
                              const int *band_idx,
                              int n_use,
                              const notomo_ws_t *ws,
                              double tau_ns) {
    double score = 0.0, wtot = 0.0, tau_s = tau_ns * 1.0e-9;
    for (int u = 0; u < n_use; ++u) {
        const notomo_band_in_t *b = NULL;
        double br = 0.0, bi = 0.0;
        if (ws->band_used[u] < 0.5) { continue; }
        b = &scene->bands[band_idx[u]];
        for (int m = 0; m < b->n_crs; ++m) {
            double ang = 2.0 * NOTOMO_PI * b->df_hz[m] * tau_s;
            double c = cos(ang), s = sin(ang);
            br += ws->work_re[u][m] * c - ws->work_im[u][m] * s;
            bi += ws->work_re[u][m] * s + ws->work_im[u][m] * c;
        }
        br /= (double)b->n_crs;
        bi /= (double)b->n_crs;
        score += ws->weights[u] * (br * br + bi * bi);
        wtot += ws->weights[u];
    }
    return (wtot > 0.0) ? (score / wtot) : 0.0;
}

static double search_peak_tau(const notomo_scene_t *scene,
                              const int *band_idx,
                              int n_use,
                              double f_ref_hz,
                              int coherent_mode,
                              const notomo_ws_t *ws,
                              double *out_score) {
    double best_t = 3.0, best_p = -1.0, ar = 0.0, ai = 0.0;
    int n_grid = coherent_mode ? 1000 : 500;
    double step = coherent_mode ? 0.25 : 0.5;
    for (int g = 0; g < n_grid; ++g) {
        double t = 3.0 + (double)g * step;
        double p = coherent_mode
                       ? eval_coherent(scene, band_idx, n_use, f_ref_hz, ws, t, &ar, &ai)
                       : eval_incoherent(scene, band_idx, n_use, ws, t);
        if (p > best_p) { best_p = p; best_t = t; }
    }
    double fsteps[2] = { 0.06, 0.01 };
    for (int st = 0; st < 2; ++st) {
        double c = best_t;
        for (int k = -5; k <= 5; ++k) {
            double t = c + (double)k * fsteps[st];
            if (t < 3.0 || t > 450.0) { continue; }
            double p = coherent_mode
                           ? eval_coherent(scene, band_idx, n_use, f_ref_hz, ws, t, &ar, &ai)
                           : eval_incoherent(scene, band_idx, n_use, ws, t);
            if (p > best_p) { best_p = p; best_t = t; }
        }
    }
    *out_score = best_p;
    return best_t;
}

static void subtract_atom_coh(const notomo_scene_t *scene,
                              const int *band_idx,
                              int n_use,
                              double f_ref_hz,
                              notomo_ws_t *ws,
                              double tau_ns,
                              double ar,
                              double ai,
                              double br,
                              double bi) {
    double tau_s = tau_ns * 1.0e-9;
    for (int u = 0; u < n_use; ++u) {
        const notomo_band_in_t *b = NULL;
        double x = 0.0, cr = 0.0, ci = 0.0;
        if (ws->band_used[u] < 0.5) { continue; }
        b = &scene->bands[band_idx[u]];
        x = log(b->carrier_hz / f_ref_hz);
        cr = ar + br * x;
        ci = ai + bi * x;
        for (int m = 0; m < b->n_crs; ++m) {
            double ang = -2.0 * NOTOMO_PI * (b->carrier_hz + b->df_hz[m] - f_ref_hz) * tau_s;
            double c = cos(ang), s = sin(ang);
            ws->work_re[u][m] -= cr * c - ci * s;
            ws->work_im[u][m] -= cr * s + ci * c;
        }
    }
}

static void subtract_atom_incoh(const notomo_scene_t *scene,
                                const int *band_idx,
                                int n_use,
                                notomo_ws_t *ws,
                                double tau_ns,
                                double *out_band_amp) {
    double tau_s = tau_ns * 1.0e-9;
    for (int u = 0; u < n_use; ++u) {
        const notomo_band_in_t *b = NULL;
        double cr = 0.0, ci = 0.0;
        if (ws->band_used[u] < 0.5) { out_band_amp[u] = 0.0; continue; }
        b = &scene->bands[band_idx[u]];
        for (int m = 0; m < b->n_crs; ++m) {
            double ang = 2.0 * NOTOMO_PI * b->df_hz[m] * tau_s;
            double c = cos(ang), s = sin(ang);
            cr += ws->work_re[u][m] * c - ws->work_im[u][m] * s;
            ci += ws->work_re[u][m] * s + ws->work_im[u][m] * c;
        }
        cr /= (double)b->n_crs;
        ci /= (double)b->n_crs;
        out_band_amp[u] = hypot(cr, ci);
        for (int m = 0; m < b->n_crs; ++m) {
            double ang = -2.0 * NOTOMO_PI * b->df_hz[m] * tau_s;
            double c = cos(ang), s = sin(ang);
            ws->work_re[u][m] -= cr * c - ci * s;
            ws->work_im[u][m] -= cr * s + ci * c;
        }
    }
}

static void solve_gtd_atom(const notomo_scene_t *scene,
                           const int *band_idx,
                           int n_use,
                           double f_ref_hz,
                           const notomo_ws_t *ws,
                           double tau_ns,
                           double *out_ar,
                           double *out_ai,
                           double *out_br,
                           double *out_bi) {
    double s0 = 0.0, sx = 0.0, sxx = 0.0;
    double y0r = 0.0, y0i = 0.0, y1r = 0.0, y1i = 0.0;
    double tau_s = tau_ns * 1.0e-9, det = 0.0;
    for (int u = 0; u < n_use; ++u) {
        const notomo_band_in_t *b = NULL;
        double w = 0.0, x = 0.0, cr = 0.0, ci = 0.0;
        if (ws->band_used[u] < 0.5) { continue; }
        b = &scene->bands[band_idx[u]];
        w = ws->weights[u];
        x = log(b->carrier_hz / f_ref_hz);
        for (int m = 0; m < b->n_crs; ++m) {
            double ang = 2.0 * NOTOMO_PI * (b->carrier_hz + b->df_hz[m] - f_ref_hz) * tau_s;
            double c = cos(ang), s = sin(ang);
            cr += ws->work_re[u][m] * c - ws->work_im[u][m] * s;
            ci += ws->work_re[u][m] * s + ws->work_im[u][m] * c;
        }
        cr /= (double)b->n_crs;
        ci /= (double)b->n_crs;
        s0 += w; sx += w * x; sxx += w * x * x;
        y0r += w * cr; y0i += w * ci;
        y1r += w * x * cr; y1i += w * x * ci;
    }
    det = s0 * sxx - sx * sx;
    if (det < 1.0e-6) {
        *out_ar = (s0 > 0.0) ? (y0r / s0) : 0.0;
        *out_ai = (s0 > 0.0) ? (y0i / s0) : 0.0;
        *out_br = 0.0; *out_bi = 0.0;
        return;
    }
    *out_ar = (sxx * y0r - sx * y1r) / det;
    *out_ai = (sxx * y0i - sx * y1i) / det;
    *out_br = (s0 * y1r - sx * y0r) / det;
    *out_bi = (s0 * y1i - sx * y0i) / det;
}

static void relax_refine_coherent(const notomo_scene_t *scene,
                                  const int *band_idx,
                                  int n_use,
                                  double f_ref_hz,
                                  notomo_ws_t *ws,
                                  int n_taps) {
    for (int cyc = 0; cyc < 24; ++cyc) {
        for (int p = 0; p < n_taps; ++p) {
            double best_t = ws->tau_ns[p], best_p = -1.0;
            for (int u = 0; u < n_use; ++u) {
                int nc = scene->bands[band_idx[u]].n_crs;
                if (nc > 0) {
                    memcpy(ws->work_re[u], ws->res_re[u], (size_t)nc * sizeof(double));
                    memcpy(ws->work_im[u], ws->res_im[u], (size_t)nc * sizeof(double));
                }
            }
            for (int q = 0; q < n_taps; ++q) {
                if (q != p) {
                    subtract_atom_coh(scene, band_idx, n_use, f_ref_hz, ws,
                                      ws->tau_ns[q], ws->a_re[q], ws->a_im[q],
                                      ws->b_re[q], ws->b_im[q]);
                }
            }
            if (cyc < 6) {
                for (int k = -10; k <= 10; ++k) {
                    double t = ws->tau_ns[p] + (double)k * 0.04;
                    double ar = 0.0, ai = 0.0, sc = 0.0;
                    if (t < 3.0 || t > 450.0) { continue; }
                    sc = eval_coherent(scene, band_idx, n_use, f_ref_hz, ws, t, &ar, &ai);
                    if (sc > best_p) { best_p = sc; best_t = t; }
                }
                ws->tau_ns[p] = best_t;
            }
            solve_gtd_atom(scene, band_idx, n_use, f_ref_hz, ws, ws->tau_ns[p],
                           &ws->a_re[p], &ws->a_im[p], &ws->b_re[p], &ws->b_im[p]);
        }
    }
}

static void fill_coherent_tap(const notomo_scene_t *scene,
                              const int *band_idx,
                              int n_use,
                              double f_ref_hz,
                              const notomo_ws_t *ws,
                              int p,
                              notomo_synth_tap_t *out) {
    double f_arr[NOTOMO_MAX_BANDS], a_arr[NOTOMO_MAX_BANDS], w_arr[NOTOMO_MAX_BANDS];
    int nb = 0;
    double ar = ws->a_re[p], ai = ws->a_im[p], br = ws->b_re[p], bi = ws->b_im[p];
    double amag = hypot(ar, ai);
    double g = 0.0, r2 = 0.0;
    for (int u = 0; u < n_use; ++u) {
        if (ws->band_used[u] < 0.5) { continue; }
        double f = scene->bands[band_idx[u]].carrier_hz;
        double x = log(f / f_ref_hz);
        f_arr[nb] = f;
        a_arr[nb] = hypot(ar + br * x, ai + bi * x);
        w_arr[nb] = ws->weights[u];
        nb += 1;
    }
    notomo_fit_gtd_linear(f_arr, a_arr, w_arr, nb, f_ref_hz, &g, &r2);
    out->tau_ns = ws->tau_ns[p];
    out->excess_m = ws->tau_ns[p] * 1.0e-9 * NOTOMO_C_MPS;
    out->rel_db = (amag > 1.0e-12) ? (20.0 * log10(amag)) : -120.0;
    out->gtd_gamma = g;
    out->gtd_r2 = r2;
    out->gtd_class = notomo_gtd_classify(g);
    out->bands_active = nb;
}

static int eval_2coh_all(const notomo_scene_t *scene,
                         const int *band_idx,
                         int n_use,
                         double f_ref_hz,
                         const notomo_ws_t *ws,
                         double t0,
                         double t1,
                         double *out_sc,
                         double out_c0[2],
                         double out_c1[2]) {
    double gr = 0.0, gi = 0.0, y0r = 0.0, y0i = 0.0, y1r = 0.0, y1i = 0.0, wt = 0.0;
    for (int u = 0; u < n_use; ++u) {
        if (ws->band_used[u] < 0.5) { continue; }
        const notomo_band_in_t *b = &scene->bands[band_idx[u]];
        double w = ws->weights[u], n = (double)b->n_crs;
        double bgr = 0.0, bgi = 0.0, b0r = 0.0, b0i = 0.0, b1r = 0.0, b1i = 0.0;
        for (int m = 0; m < b->n_crs; ++m) {
            double frel = b->carrier_hz + b->df_hz[m] - f_ref_hz;
            double a0 = 2.0 * NOTOMO_PI * frel * (t0 * 1.0e-9);
            double a1 = 2.0 * NOTOMO_PI * frel * (t1 * 1.0e-9);
            double c0 = cos(a0), s0 = sin(a0), c1 = cos(a1), s1 = sin(a1);
            bgr += cos(a0 - a1); bgi += sin(a0 - a1);
            b0r += ws->res_re[u][m] * c0 - ws->res_im[u][m] * s0;
            b0i += ws->res_re[u][m] * s0 + ws->res_im[u][m] * c0;
            b1r += ws->res_re[u][m] * c1 - ws->res_im[u][m] * s1;
            b1i += ws->res_re[u][m] * s1 + ws->res_im[u][m] * c1;
        }
        gr += w * bgr / n; gi += w * bgi / n;
        y0r += w * b0r / n; y0i += w * b0i / n;
        y1r += w * b1r / n; y1i += w * b1i / n; wt += w;
    }
    if (wt <= 0.0) { return 0; }
    gr /= wt; gi /= wt; y0r /= wt; y0i /= wt; y1r /= wt; y1i /= wt;
    double det = 1.0 - (gr * gr + gi * gi);
    if (det < 0.15) { return 0; }
    out_c0[0] = (y0r - (gr * y1r - gi * y1i)) / det;
    out_c0[1] = (y0i - (gr * y1i + gi * y1r)) / det;
    out_c1[0] = (y1r - (gr * y0r + gi * y0i)) / det;
    out_c1[1] = (y1i - (gr * y0i - gi * y0r)) / det;
    *out_sc = (out_c0[0] * y0r + out_c0[1] * y0i) + (out_c1[0] * y1r + out_c1[1] * y1i);
    return 1;
}

static void seed_coherent_pair(const notomo_scene_t *scene,
                               const int *band_idx,
                               int n_use,
                               double f_ref_hz,
                               notomo_ws_t *ws,
                               int *out_n) {
    double tc = 32.0, best_e = -1.0;
    for (int g = 6; g <= 250; ++g) {
        double sc = eval_incoherent(scene, band_idx, n_use, ws, (double)g);
        if (sc > best_e) { best_e = sc; tc = (double)g; }
    }
    double best_1sc = -1.0, bt_1 = tc, b1r = 0.0, b1i = 0.0;
    for (int i = -16; i <= 16; ++i) {
        double t = tc + (double)i * 0.5, ar = 0.0, ai = 0.0, sc = 0.0;
        if (t >= 3.0 && (sc = eval_coherent(scene, band_idx, n_use, f_ref_hz, ws, t, &ar, &ai)) > best_1sc) {
            best_1sc = sc; bt_1 = t; b1r = ar; b1i = ai;
        }
    }
    double best_sc = -1.0, bt0 = tc - 2.0, bt1 = tc + 2.0, c0[2], c1[2], sc = 0.0;
    for (int i = -16; i <= 0; ++i) {
        double t0 = tc + (double)i * 0.5;
        for (int j = i + 4; j <= 16; ++j) {
            double t1 = tc + (double)j * 0.5;
            if (t0 >= 3.0 && eval_2coh_all(scene, band_idx, n_use, f_ref_hz, ws, t0, t1, &sc, c0, c1) &&
                sc > best_sc) {
                best_sc = sc; bt0 = t0; bt1 = t1;
                ws->a_re[0] = c0[0]; ws->a_im[0] = c0[1]; ws->b_re[0] = 0.0; ws->b_im[0] = 0.0;
                ws->a_re[1] = c1[0]; ws->a_im[1] = c1[1]; ws->b_re[1] = 0.0; ws->b_im[1] = 0.0;
            }
        }
    }
    if (best_sc < 1.15 * best_1sc) {
        ws->tau_ns[0] = bt_1;
        ws->a_re[0] = b1r; ws->a_im[0] = b1i; ws->b_re[0] = 0.0; ws->b_im[0] = 0.0;
        *out_n = 1;
        return;
    }
    ws->tau_ns[0] = bt0; ws->tau_ns[1] = bt1;
    *out_n = 2;
}

int notomo_synth_multiband(const notomo_scene_t *scene,
                           const int *band_idx,
                           int n_use,
                           double f_ref_hz,
                           int coherent_mode,
                           notomo_ws_t *ws,
                           notomo_synth_tap_t *out_taps,
                           int *out_n_taps) {
    int n_found = 0;
    *out_n_taps = 0;
    for (int u = 0; u < n_use; ++u) {
        int nc = scene->bands[band_idx[u]].n_crs;
        if (nc > 0) {
            memcpy(ws->work_re[u], ws->res_re[u], (size_t)nc * sizeof(double));
            memcpy(ws->work_im[u], ws->res_im[u], (size_t)nc * sizeof(double));
        }
    }
    if (coherent_mode) {
        seed_coherent_pair(scene, band_idx, n_use, f_ref_hz, ws, &n_found);
        relax_refine_coherent(scene, band_idx, n_use, f_ref_hz, ws, n_found);
        for (int p = 0; p < n_found; ++p) {
            fill_coherent_tap(scene, band_idx, n_use, f_ref_hz, ws, p, &out_taps[p]);
        }
        *out_n_taps = n_found;
        return NOTOMO_OK;
    }
    for (int p = 0; p < NOTOMO_MAX_TAPS; ++p) {
        double score = 0.0, t = search_peak_tau(scene, band_idx, n_use, f_ref_hz, 0, ws, &score);
        double bamp[NOTOMO_MAX_BANDS], bf[NOTOMO_MAX_BANDS], bw[NOTOMO_MAX_BANDS];
        double g = 0.0, r2 = 0.0, amean = 0.0;
        int nb = 0;
        if (score < 4.0e-4) { break; }
        subtract_atom_incoh(scene, band_idx, n_use, ws, t, bamp);
        for (int u = 0; u < n_use; ++u) {
            if (ws->band_used[u] > 0.5) {
                bf[nb] = scene->bands[band_idx[u]].carrier_hz;
                bw[nb] = ws->weights[u];
                bamp[nb] = bamp[u];
                amean += bamp[u] * ws->weights[u];
                nb += 1;
            }
        }
        notomo_fit_gtd_linear(bf, bamp, bw, nb, f_ref_hz, &g, &r2);
        out_taps[n_found].tau_ns = t;
        out_taps[n_found].excess_m = t * 1.0e-9 * NOTOMO_C_MPS;
        out_taps[n_found].rel_db = (amean > 1.0e-12) ? (20.0 * log10(amean)) : -120.0;
        out_taps[n_found].gtd_gamma = g; out_taps[n_found].gtd_r2 = r2;
        out_taps[n_found].gtd_class = notomo_gtd_classify(g);
        out_taps[n_found].bands_active = nb;
        n_found += 1;
    }
    *out_n_taps = n_found;
    return NOTOMO_OK;
}
