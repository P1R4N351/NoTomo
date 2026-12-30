/* SPDX-License-Identifier: AGPL-3.0-or-later */
#include "notomo.h"
#include "notomo_trig.h"

#include <math.h>
#include <string.h>

typedef struct {
    double t0;
    double t1;
    double ph0r;
    double ph0i;
    double ph1r;
    double ph1i;
    double ab[4];
} lobo_pair_t;

typedef struct {
    float hr[NOTOMO_MAX_CRS];
    float hi[NOTOMO_MAX_CRS];
    float df[NOTOMO_MAX_CRS];
    float u[NOTOMO_MAX_CRS];
    float c0[NOTOMO_MAX_CRS];
    float s0[NOTOMO_MAX_CRS];
    int n_crs;
    double y0r;
    double y0i;
    double e_tot;
} band_f32_t;

static void init_band_f32(const notomo_band_in_t *b, band_f32_t *bf, double *out_su) {
    double mean = 0.0, su = 0.0, e_tot = 0.0, n = (double)b->n_crs;
    bf->n_crs = b->n_crs;
    for (int m = 0; m < b->n_crs; ++m) {
        bf->hr[m] = (float)b->h_re[m];
        bf->hi[m] = (float)b->h_im[m];
        bf->df[m] = (float)b->df_hz[m];
        mean += b->df_hz[m];
        e_tot += b->h_re[m] * b->h_re[m] + b->h_im[m] * b->h_im[m];
    }
    mean /= n;
    for (int m = 0; m < b->n_crs; ++m) {
        double u = (b->df_hz[m] - mean) * 1.0e-7;
        bf->u[m] = (float)u;
        su += u * u;
    }
    bf->e_tot = e_tot;
    *out_su = su / n;
}

static void prep_taylor_t0(band_f32_t *p, double t0) {
    const double t0_s = t0 * 1.0e-9, two_pi = 6.28318530717958647692;
    float y0r = 0.0f, y0i = 0.0f, c = 1.0f, s = 0.0f, dc = 1.0f, ds = 0.0f, step = -1.0e9f;
    int run = 0;
    for (int m = 0; m < p->n_crs; ++m) {
        float d = (m > 0) ? (p->df[m] - p->df[m - 1]) : -1.0e9f;
        if (m == 0 || run >= 32 || fabsf(d - step) > 1.0f) {
            notomo_sincosf(two_pi * (double)p->df[m] * t0_s, &c, &s);
            if (m + 1 < p->n_crs) {
                step = p->df[m + 1] - p->df[m];
                notomo_sincosf(two_pi * (double)step * t0_s, &dc, &ds);
            }
            run = 0;
        } else {
            float nc = c * dc - s * ds;
            s = s * dc + c * ds;
            c = nc;
        }
        p->c0[m] = c;
        p->s0[m] = s;
        y0r += p->hr[m] * c - p->hi[m] * s;
        y0i += p->hr[m] * s + p->hi[m] * c;
        run += 1;
    }
    p->y0r = (double)y0r / (double)p->n_crs;
    p->y0i = (double)y0i / (double)p->n_crs;
}

static void accum_taylor_t1(const band_f32_t *p, double t1, float acc[8]) {
    const double t1_s = t1 * 1.0e-9, two_pi = 6.28318530717958647692;
    float gr = 0.0f, gi = 0.0f, hr = 0.0f, hi = 0.0f;
    float y1r = 0.0f, y1i = 0.0f, y2r = 0.0f, y2i = 0.0f;
    float c1 = 1.0f, s1 = 0.0f, dc = 1.0f, ds = 0.0f, step = -1.0e9f;
    int run = 0;
    for (int m = 0; m < p->n_crs; ++m) {
        float d = (m > 0) ? (p->df[m] - p->df[m - 1]) : -1.0e9f;
        if (m == 0 || run >= 32 || fabsf(d - step) > 1.0f) {
            notomo_sincosf(two_pi * (double)p->df[m] * t1_s, &c1, &s1);
            if (m + 1 < p->n_crs) {
                step = p->df[m + 1] - p->df[m];
                notomo_sincosf(two_pi * (double)step * t1_s, &dc, &ds);
            }
            run = 0;
        } else {
            float nc = c1 * dc - s1 * ds;
            s1 = s1 * dc + c1 * ds;
            c1 = nc;
        }
        float u = p->u[m], cd = p->c0[m] * c1 + p->s0[m] * s1, sd = p->s0[m] * c1 - p->c0[m] * s1;
        float yr = p->hr[m] * c1 - p->hi[m] * s1, yi = p->hr[m] * s1 + p->hi[m] * c1;
        gr += cd; gi += sd; hr += u * cd; hi += u * sd;
        y1r += yr; y1i += yi; y2r += u * yr; y2i += u * yi;
        run += 1;
    }
    acc[0] = gr; acc[1] = gi; acc[2] = hr; acc[3] = hi;
    acc[4] = y1r; acc[5] = y1i; acc[6] = y2r; acc[7] = y2i;
}

static int solve_taylor3_band(const band_f32_t *p, double su, double t1, double *out_err,
                              double *out_c0r, double *out_c0i, double *out_c1m) {
    float acc[8];
    double inv_n = 1.0 / (double)p->n_crs;
    if (su < 1.0e-9) { return 0; }
    accum_taylor_t1(p, t1, acc);
    double gr = (double)acc[0] * inv_n, gi = (double)acc[1] * inv_n;
    double hr = (double)acc[2] * inv_n, hi = (double)acc[3] * inv_n;
    double y1r = (double)acc[4] * inv_n, y1i = (double)acc[5] * inv_n;
    double y2r = (double)acc[6] * inv_n, y2i = (double)acc[7] * inv_n;
    double det = 1.0 - (gr * gr + gi * gi) - (hr * hr + hi * hi) / su;
    if (det < 0.08) { return 0; }
    double tr = p->y0r - (gr * y1r - gi * y1i) - (hr * y2r - hi * y2i) / su;
    double ti = p->y0i - (gr * y1i + gi * y1r) - (hr * y2i + hi * y2r) / su;
    double c0r = tr / det, c0i = ti / det;
    double c1r = y1r - (gr * c0r + gi * c0i), c1i = y1i - (gr * c0i - gi * c0r);
    double c2r = (y2r - (hr * c0r + hi * c0i)) / su;
    double c2i = (y2i - (hr * c0i - hi * c0r)) / su;
    double fit = (c0r * p->y0r + c0i * p->y0i) + (c1r * y1r + c1i * y1i) + (c2r * y2r + c2i * y2i);
    *out_err = p->e_tot - (double)p->n_crs * fit;
    *out_c0r = c0r; *out_c0i = c0i; *out_c1m = hypot(c1r, c1i);
    return 1;
}

static void refine_taylor3_los(band_f32_t *p, double su, double tc,
                               double *out_t0, double *out_ar, double *out_ai) {
    double best_e = 1.0e30, best_t0 = tc, best_dt = 32.0;
    double best_c0r = *out_ar, best_c0i = *out_ai, best_c1m = 0.0;
    int found = 0;
    for (int k0 = -16; k0 <= 16; ++k0) {
        double t0 = tc + 0.5 * (double)k0;
        prep_taylor_t0(p, t0);
        for (int dt = 20; dt <= 84; dt += 2) {
            double e = 0.0, c0r = 0.0, c0i = 0.0, c1m = 0.0;
            if (solve_taylor3_band(p, su, t0 + (double)dt, &e, &c0r, &c0i, &c1m) &&
                hypot(c0r, c0i) > 1.5 * c1m && e < best_e) {
                best_e = e; best_t0 = t0; best_dt = (double)dt;
                best_c0r = c0r; best_c0i = c0i; best_c1m = c1m; found = 1;
            }
        }
    }
    if (!found || best_c1m < 0.03 * hypot(best_c0r, best_c0i)) { return; }
    for (int s = 0; s < 2; ++s) {
        double step = (s == 0) ? 0.20 : 0.05, ct0 = best_t0, cdt = best_dt;
        for (int k0 = -4; k0 <= 4; ++k0) {
            double t0 = ct0 + (double)k0 * step;
            prep_taylor_t0(p, t0);
            for (int kd = -4; kd <= 4; ++kd) {
                double dt = cdt + (double)kd * step;
                double e = 0.0, c0r = 0.0, c0i = 0.0, c1m = 0.0;
                if (dt >= 20.0 && solve_taylor3_band(p, su, t0 + dt, &e, &c0r, &c0i, &c1m) &&
                    hypot(c0r, c0i) > 1.5 * c1m && e < best_e) {
                    best_e = e; best_t0 = t0; best_dt = dt;
                    best_c0r = c0r; best_c0i = c0i;
                }
            }
        }
    }
    *out_t0 = best_t0; *out_ar = best_c0r; *out_ai = best_c0i;
}

int notomo_anchor_band_los(const notomo_band_in_t *b, double *out_tau0_ns,
                           double *out_res_re, double *out_res_im) {
    band_f32_t bf;
    double su = 0.0, best_t = 0.0, best_p = -1.0, ar = 0.0, ai = 0.0, amag2 = 0.0;
    if (b == NULL || out_tau0_ns == NULL || out_res_re == NULL || out_res_im == NULL) {
        return NOTOMO_ERR_ARG;
    }
    if (b->n_crs < 4 || b->n_crs > NOTOMO_MAX_CRS) { return NOTOMO_ERR_MATH; }
    init_band_f32(b, &bf, &su);
    for (int k = -80; k <= 80; ++k) {
        double t = (double)k, cr = 0.0, ci = 0.0;
        notomo_corr_f32(bf.hr, bf.hi, bf.df, b->n_crs, 0.0, t, &cr, &ci);
        if (cr * cr + ci * ci > best_p) { best_p = cr * cr + ci * ci; best_t = t; }
    }
    notomo_corr_f32(bf.hr, bf.hi, bf.df, b->n_crs, 0.0, best_t, &ar, &ai);
    ar /= (double)b->n_crs; ai /= (double)b->n_crs;
    refine_taylor3_los(&bf, su, best_t, &best_t, &ar, &ai);
    amag2 = ar * ar + ai * ai;
    if (!isfinite(amag2) || amag2 < 1.0e-18) { return NOTOMO_ERR_MATH; }
    for (int m = 0; m < b->n_crs; ++m) {
        double ang = 2.0 * NOTOMO_PI * b->df_hz[m] * (best_t * 1.0e-9);
        double c = 0.0, s = 0.0;
        notomo_sincos(ang, &c, &s);
        double hr = b->h_re[m] * c - b->h_im[m] * s;
        double hi = b->h_re[m] * s + b->h_im[m] * c;
        out_res_re[m] = (hr * ar + hi * ai) / amag2 - 1.0;
        out_res_im[m] = (hi * ar - hr * ai) / amag2;
    }
    *out_tau0_ns = best_t;
    return NOTOMO_OK;
}

int notomo_prepare_residuals(const notomo_scene_t *scene, const int *band_idx,
                             int n_use, notomo_ws_t *ws, notomo_report_t *rep) {
    double wsum = 0.0;
    for (int u = 0; u < n_use; ++u) {
        const notomo_band_in_t *b = &scene->bands[band_idx[u]];
        double tau0 = 0.0;
        ws->band_used[u] = 0.0; ws->weights[u] = 0.0;
        if (b->n_crs >= 4 &&
            notomo_anchor_band_los(b, &tau0, ws->res_re[u], ws->res_im[u]) == NOTOMO_OK) {
            double snr_lin = pow(10.0, (b->sinr_db > 30.0 ? 30.0 : b->sinr_db) * 0.1);
            for (int m = 0; m < b->n_crs; ++m) {
                ws->wf_re[u][m] = (float)ws->res_re[u][m];
                ws->wf_im[u][m] = (float)ws->res_im[u][m];
                ws->wf_df[u][m] = (float)b->df_hz[m];
            }
            ws->band_los_ns[u] = tau0; ws->band_used[u] = 1.0;
            ws->weights[u] = (snr_lin > 0.1) ? snr_lin : 0.1;
            rep->los_tau0_ns[band_idx[u]] = tau0;
            wsum += ws->weights[u];
        }
    }
    if (wsum <= 0.0) { return NOTOMO_ERR_MATH; }
    for (int u = 0; u < n_use; ++u) { ws->weights[u] /= wsum; }
    return NOTOMO_OK;
}

static double find_env_center(const notomo_scene_t *scene, const int *band_idx,
                              int n_use, int hold, const notomo_ws_t *ws) {
    double best_t = 32.0, best_p = -1.0;
    for (int g = 6; g <= 250; ++g) {
        double t = (double)g, p = 0.0;
        int cnt = 0;
        for (int u = 0; u < n_use; ++u) {
            if (u == hold || ws->band_used[u] < 0.5) { continue; }
            const notomo_band_in_t *b = &scene->bands[band_idx[u]];
            double cr = 0.0, ci = 0.0;
            notomo_corr_f32(ws->wf_re[u], ws->wf_im[u], ws->wf_df[u], b->n_crs, 0.0, t, &cr, &ci);
            cr /= (double)b->n_crs; ci /= (double)b->n_crs;
            p += cr * cr + ci * ci; cnt += 1;
        }
        if (cnt > 0 && p > best_p) { best_p = p; best_t = t; }
    }
    return best_t;
}

static double fold_gap_weight(const notomo_scene_t *scene, const int *band_idx,
                              int n_use, int hold, const notomo_ws_t *ws) {
    double f[NOTOMO_MAX_BANDS];
    int nt = 0;
    for (int u = 0; u < n_use; ++u) {
        if (u != hold && ws->band_used[u] >= 0.5 && nt < NOTOMO_MAX_BANDS) {
            f[nt] = scene->bands[band_idx[u]].carrier_hz;
            nt += 1;
        }
    }
    if (nt < 2) { return 1.0e-5; }
    for (int i = 0; i < nt; ++i) {
        for (int j = i + 1; j < nt; ++j) {
            if (f[j] < f[i]) { double tmp = f[i]; f[i] = f[j]; f[j] = tmp; }
        }
    }
    double span = f[nt - 1] - f[0], max_gap = 0.0;
    for (int i = 0; i < nt - 1; ++i) {
        double gap = f[i + 1] - f[i];
        if (gap > max_gap) { max_gap = gap; }
    }
    double fill = (span > 0.0) ? (1.0 - max_gap / span) : 1.0;
    return fill * fill * fill + 1.0e-5;
}

static int solve_4x4_lin(double a[4][4], double b[4], double x[4]) {
    for (int col = 0; col < 4; ++col) {
        int piv = col;
        double best = fabs(a[col][col]);
        for (int r = col + 1; r < 4; ++r) {
            double v = fabs(a[r][col]);
            if (v > best) { best = v; piv = r; }
        }
        if (best < 1.0e-12) { return 0; }
        if (piv != col) {
            for (int c = col; c < 4; ++c) {
                double t = a[col][c]; a[col][c] = a[piv][c]; a[piv][c] = t;
            }
            double tb = b[col]; b[col] = b[piv]; b[piv] = tb;
        }
        for (int r = col + 1; r < 4; ++r) {
            double fac = a[r][col] / a[col][col];
            for (int c = col; c < 4; ++c) { a[r][c] -= fac * a[col][c]; }
            b[r] -= fac * b[col];
        }
    }
    for (int r = 3; r >= 0; --r) {
        double s = b[r];
        for (int c = r + 1; c < 4; ++c) { s -= a[r][c] * x[c]; }
        x[r] = s / a[r][r];
    }
    return 1;
}

static void precompute_lobo_grid(const notomo_scene_t *scene, const int *band_idx,
                                 int n_use, int hold, double f_ref_hz,
                                 double t_base, int n_grid, notomo_ws_t *ws) {
    for (int u = 0; u < n_use; ++u) {
        if (u == hold || ws->band_used[u] < 0.5) { continue; }
        const notomo_band_in_t *b = &scene->bands[band_idx[u]];
        double inv_n = 1.0 / (double)b->n_crs;
        for (int g = 0; g < n_grid; ++g) {
            double sr = 0.0, si = 0.0;
            notomo_corr_f32(ws->wf_re[u], ws->wf_im[u], ws->wf_df[u], b->n_crs,
                            b->carrier_hz - f_ref_hz, t_base + 0.5 * (double)g, &sr, &si);
            ws->lobo_re[u][g] = sr * inv_n;
            ws->lobo_im[u][g] = si * inv_n;
        }
    }
}

static int solve_realgtd_4x4(int n_use, int hold, const notomo_ws_t *ws,
                             int gi, int gj, int nt, const double *xb,
                             const double *gvr, const double *gvi,
                             const double ph[4], double *out_sc, double ab_out[4]) {
    double inv_t = 1.0 / (double)nt, s0 = (double)nt;
    double pr = ph[0] * ph[2] + ph[1] * ph[3], pi = ph[0] * ph[3] - ph[1] * ph[2];
    double sx = 0.0, sxx = 0.0, c00 = 0.0, cx = 0.0, cxx = 0.0;
    double rhs[4] = { 0.0, 0.0, 0.0, 0.0 };
    int k = 0;
    for (int u = 0; u < n_use; ++u) {
        if (u == hold || ws->band_used[u] < 0.5) { continue; }
        double cr = pr * gvr[k] - pi * gvi[k];
        double r0 = ph[0] * ws->lobo_re[u][gi] + ph[1] * ws->lobo_im[u][gi];
        double r1 = ph[2] * ws->lobo_re[u][gj] + ph[3] * ws->lobo_im[u][gj];
        sx += xb[k]; sxx += xb[k] * xb[k];
        c00 += cr; cx += xb[k] * cr; cxx += xb[k] * xb[k] * cr;
        rhs[0] += r0; rhs[1] += xb[k] * r0; rhs[2] += r1; rhs[3] += xb[k] * r1;
        k += 1;
    }
    double mat[4][4] = {
        { s0 * inv_t,  sx * inv_t,          c00 * inv_t, cx * inv_t },
        { sx * inv_t,  sxx * inv_t + 0.007, cx * inv_t,  cxx * inv_t },
        { c00 * inv_t, cx * inv_t,          s0 * inv_t,  sx * inv_t },
        { cx * inv_t,  cxx * inv_t,         sx * inv_t,  sxx * inv_t + 0.007 }
    };
    double rb[4] = { rhs[0] * inv_t, rhs[1] * inv_t, rhs[2] * inv_t, rhs[3] * inv_t };
    double rsave[4] = { rb[0], rb[1], rb[2], rb[3] };
    if (!solve_4x4_lin(mat, rb, ab_out)) { return 0; }
    if (ab_out[0] <= 0.0 || ab_out[2] <= 0.0 ||
        fabs(ab_out[1]) > 1.8 * ab_out[0] || fabs(ab_out[3]) > 1.8 * ab_out[2]) {
        return 0;
    }
    *out_sc = rsave[0] * ab_out[0] + rsave[1] * ab_out[1] +
              rsave[2] * ab_out[2] + rsave[3] * ab_out[3];
    return 1;
}

static void precompute_lobo_dt(const notomo_scene_t *scene, const int *band_idx,
                               int n_use, int hold, double f_ref_hz,
                               const notomo_ws_t *ws,
                               double gvr_tab[21][NOTOMO_MAX_BANDS],
                               double gvi_tab[21][NOTOMO_MAX_BANDS],
                               double xb[NOTOMO_MAX_BANDS], int *out_nt) {
    int nt = 0;
    for (int u = 0; u < n_use; ++u) {
        if (u == hold || ws->band_used[u] < 0.5) { continue; }
        const notomo_band_in_t *b = &scene->bands[band_idx[u]];
        xb[nt] = log(b->carrier_hz / f_ref_hz);
        for (int d = 4; d <= 20; ++d) {
            double gr = 0.0, gi_b = 0.0;
            notomo_mean_phasor_f32(ws->wf_df[u], b->n_crs, b->carrier_hz - f_ref_hz,
                                   0.5 * (double)d, &gr, &gi_b);
            gvr_tab[d][nt] = gr;
            gvi_tab[d][nt] = -gi_b;
        }
        nt += 1;
    }
    *out_nt = nt;
}

static int eval_pair_realgtd(int n_use, int hold, const notomo_ws_t *ws,
                             int gi, int gj, int nt, const double *xb,
                             const double *gvr, const double *gvi,
                             double t0, double t1,
                             double *out_sc, lobo_pair_t *out_p) {
    double y0r = 0.0, y0i = 0.0, y1r = 0.0, y1i = 0.0, g01r = 0.0, g01i = 0.0;
    int k = 0;
    if (nt < 2) { return 0; }
    for (int u = 0; u < n_use; ++u) {
        if (u == hold || ws->band_used[u] < 0.5) { continue; }
        g01r += gvr[k]; g01i += gvi[k];
        y0r += ws->lobo_re[u][gi]; y0i += ws->lobo_im[u][gi];
        y1r += ws->lobo_re[u][gj]; y1i += ws->lobo_im[u][gj];
        k += 1;
    }
    double inv_t = 1.0 / (double)nt;
    g01r *= inv_t; g01i *= inv_t; y0r *= inv_t; y0i *= inv_t; y1r *= inv_t; y1i *= inv_t;
    double det = 1.0 - (g01r * g01r + g01i * g01i);
    if (det < 0.15) { return 0; }
    double c0r = (y0r - (g01r * y1r - g01i * y1i)) / det;
    double c0i = (y0i - (g01r * y1i + g01i * y1r)) / det;
    double c1r = (y1r - (g01r * y0r + g01i * y0i)) / det;
    double c1i = (y1i - (g01r * y0i - g01i * y0r)) / det;
    double m0 = hypot(c0r, c0i) + 1.0e-18, m1 = hypot(c1r, c1i) + 1.0e-18;
    double ph[4] = { c0r / m0, c0i / m0, c1r / m1, c1i / m1 };
    if (!solve_realgtd_4x4(n_use, hold, ws, gi, gj, nt, xb, gvr, gvi, ph, out_sc, out_p->ab)) {
        return 0;
    }
    out_p->t0 = t0; out_p->t1 = t1;
    out_p->ph0r = ph[0]; out_p->ph0i = ph[1]; out_p->ph1r = ph[2]; out_p->ph1i = ph[3];
    return 1;
}

static double eval_hold_eta(const notomo_band_in_t *bh, const double *res_re, const double *res_im,
                            double f_ref_hz, int use_pair, double t1_single,
                            double b1r, double b1i, const lobo_pair_t *bp) {
    double e_tot = 0.0, e_res = 0.0, xh = log(bh->carrier_hz / f_ref_hz);
    double a0 = 0.0, a1 = 0.0;
    if (use_pair) {
        a0 = bp->ab[0] + bp->ab[1] * xh; if (a0 < 0.0) { a0 = 0.0; }
        a1 = bp->ab[2] + bp->ab[3] * xh; if (a1 < 0.0) { a1 = 0.0; }
    }
    for (int m = 0; m < bh->n_crs; ++m) {
        double frel = bh->carrier_hz + bh->df_hz[m] - f_ref_hz, pr = 0.0, pi = 0.0;
        if (use_pair) {
            double ang0 = -2.0 * NOTOMO_PI * frel * (bp->t0 * 1.0e-9);
            double ang1 = -2.0 * NOTOMO_PI * frel * (bp->t1 * 1.0e-9);
            double c0 = 0.0, s0 = 0.0, c1 = 0.0, s1 = 0.0;
            notomo_sincos(ang0, &c0, &s0);
            notomo_sincos(ang1, &c1, &s1);
            pr = a0 * (bp->ph0r * c0 - bp->ph0i * s0) + a1 * (bp->ph1r * c1 - bp->ph1i * s1);
            pi = a0 * (bp->ph0r * s0 + bp->ph0i * c0) + a1 * (bp->ph1r * s1 + bp->ph1i * c1);
        } else {
            double ang = -2.0 * NOTOMO_PI * frel * (t1_single * 1.0e-9);
            double c = 0.0, s = 0.0;
            notomo_sincos(ang, &c, &s);
            pr = b1r * c - b1i * s; pi = b1r * s + b1i * c;
        }
        e_tot += res_re[m] * res_re[m] + res_im[m] * res_im[m];
        e_res += (res_re[m] - pr) * (res_re[m] - pr) + (res_im[m] - pi) * (res_im[m] - pi);
    }
    if (e_tot <= 1.0e-12) { return -1.0; }
    double eta = (e_tot - e_res) / e_tot;
    return (eta < 0.0) ? 0.0 : ((eta > 1.0) ? 1.0 : eta);
}

static double eval_fold_lobo(const notomo_scene_t *scene, const int *band_idx,
                             int n_use, int hold, double f_ref_hz, notomo_ws_t *ws) {
    const int n_grid = 27;
    double tc = find_env_center(scene, band_idx, n_use, hold, ws);
    double t_base = (tc - 6.5 > 3.0) ? (tc - 6.5) : 3.0;
    double best_1 = -1.0, bt1 = t_base, b1r = 0.0, b1i = 0.0, best_2 = -1.0;
    double gvr_tab[21][NOTOMO_MAX_BANDS], gvi_tab[21][NOTOMO_MAX_BANDS], xb[NOTOMO_MAX_BANDS];
    int has_pair = 0, nt_tab = 0;
    lobo_pair_t bp;
    memset(&bp, 0, sizeof(bp));
    precompute_lobo_grid(scene, band_idx, n_use, hold, f_ref_hz, t_base, n_grid, ws);
    precompute_lobo_dt(scene, band_idx, n_use, hold, f_ref_hz, ws, gvr_tab, gvi_tab, xb, &nt_tab);
    for (int g = 0; g < n_grid; ++g) {
        double sr = 0.0, si = 0.0;
        int nt = 0;
        for (int u = 0; u < n_use; ++u) {
            if (u != hold && ws->band_used[u] >= 0.5) {
                sr += ws->lobo_re[u][g]; si += ws->lobo_im[u][g]; nt += 1;
            }
        }
        if (nt > 0) {
            sr /= (double)nt; si /= (double)nt;
            double p = sr * sr + si * si;
            if (p > best_1) { best_1 = p; bt1 = t_base + 0.5 * (double)g; b1r = sr; b1i = si; }
        }
    }
    for (int i = 0; i < n_grid; ++i) {
        for (int d = 4; d <= 20 && i + d < n_grid; ++d) {
            double sc = 0.0;
            lobo_pair_t cand;
            if (eval_pair_realgtd(n_use, hold, ws, i, i + d, nt_tab, xb, gvr_tab[d], gvi_tab[d],
                                  t_base + 0.5 * (double)i, t_base + 0.5 * (double)(i + d),
                                  &sc, &cand) && sc > best_2) {
                best_2 = sc; bp = cand; has_pair = 1;
            }
        }
    }
    int use_pair = (has_pair && best_2 >= 1.12 * best_1) ? 1 : 0;
    return eval_hold_eta(&scene->bands[band_idx[hold]], ws->res_re[hold], ws->res_im[hold],
                         f_ref_hz, use_pair, bt1, b1r, b1i, &bp);
}

double notomo_lobo_coherence(const notomo_scene_t *scene, const int *band_idx,
                             int n_use, double f_ref_hz, notomo_ws_t *ws) {
    double eta_sum = 0.0, w_sum = 0.0;
    for (int hold = 0; hold < n_use; ++hold) {
        if (ws->band_used[hold] < 0.5) { continue; }
        double eta = eval_fold_lobo(scene, band_idx, n_use, hold, f_ref_hz, ws);
        if (eta >= 0.0) {
            double wf = fold_gap_weight(scene, band_idx, n_use, hold, ws);
            eta_sum += wf * eta;
            w_sum += wf;
        }
    }
    return (w_sum > 0.0) ? (eta_sum / w_sum) : 0.0;
}
