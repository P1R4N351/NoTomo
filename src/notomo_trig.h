/* SPDX-License-Identifier: AGPL-3.0-or-later */
#ifndef NOTOMO_TRIG_H
#define NOTOMO_TRIG_H

#include <math.h>
#include <stdint.h>

static inline void notomo_sincosf(double ang, float *c, float *s) {
    const double two_pi = 6.28318530717958647692;
    const double inv_two_pi = 0.15915494309189533577;
    double r = ang - two_pi * (double)(int64_t)(ang * inv_two_pi);
    float rf = (float)r;
    *c = cosf(rf);
    *s = sinf(rf);
}

static inline void notomo_sincos(double ang, double *c, double *s) {
    float cf = 0.0f, sf = 0.0f;
    notomo_sincosf(ang, &cf, &sf);
    *c = (double)cf;
    *s = (double)sf;
}

static inline void notomo_corr_f32(const float *re, const float *im, const float *df_hz,
                                   int n_crs, double f_off_hz, double tau_ns,
                                   double *out_re, double *out_im) {
    const double tau_s = tau_ns * 1.0e-9, two_pi = 6.28318530717958647692;
    float sr = 0.0f, si = 0.0f, c = 1.0f, s = 0.0f, dc = 1.0f, ds = 0.0f, step = -1.0e9f;
    int run = 0;
    for (int m = 0; m < n_crs; ++m) {
        float d = (m > 0) ? (df_hz[m] - df_hz[m - 1]) : -1.0e9f;
        if (m == 0 || run >= 32 || fabsf(d - step) > 1.0f) {
            notomo_sincosf(two_pi * (f_off_hz + (double)df_hz[m]) * tau_s, &c, &s);
            if (m + 1 < n_crs) {
                step = df_hz[m + 1] - df_hz[m];
                notomo_sincosf(two_pi * (double)step * tau_s, &dc, &ds);
            }
            run = 0;
        } else {
            float nc = c * dc - s * ds;
            s = s * dc + c * ds;
            c = nc;
        }
        sr += re[m] * c - im[m] * s;
        si += re[m] * s + im[m] * c;
        run += 1;
    }
    *out_re = (double)sr;
    *out_im = (double)si;
}

static inline void notomo_mean_phasor_f32(const float *df_hz, int n_crs,
                                          double f_off_hz, double tau_ns,
                                          double *out_re, double *out_im) {
    const double tau_s = tau_ns * 1.0e-9, two_pi = 6.28318530717958647692;
    float sr = 0.0f, si = 0.0f, c = 1.0f, s = 0.0f, dc = 1.0f, ds = 0.0f, step = -1.0e9f;
    int run = 0;
    for (int m = 0; m < n_crs; ++m) {
        float d = (m > 0) ? (df_hz[m] - df_hz[m - 1]) : -1.0e9f;
        if (m == 0 || run >= 32 || fabsf(d - step) > 1.0f) {
            notomo_sincosf(two_pi * (f_off_hz + (double)df_hz[m]) * tau_s, &c, &s);
            if (m + 1 < n_crs) {
                step = df_hz[m + 1] - df_hz[m];
                notomo_sincosf(two_pi * (double)step * tau_s, &dc, &ds);
            }
            run = 0;
        } else {
            float nc = c * dc - s * ds;
            s = s * dc + c * ds;
            c = nc;
        }
        sr += c;
        si += s;
        run += 1;
    }
    *out_re = (double)sr / (double)n_crs;
    *out_im = (double)si / (double)n_crs;
}

#endif /* NOTOMO_TRIG_H */
