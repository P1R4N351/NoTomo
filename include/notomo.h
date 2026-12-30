/* SPDX-License-Identifier: AGPL-3.0-or-later */
/* NoTomo v1.0.0: Receive-only multi-band coherent-aperture, GTD diffraction
 * exponent (gamma), carrier-normalized Doppler spur filter, and 2D bistatic
 * ellipsoid cellular tomograph for ESP32-S3. Zero heap in src/, 0 B .data/.bss. */
#ifndef NOTOMO_H
#define NOTOMO_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

#define NOTOMO_VERSION      "1.0.0"
#define NOTOMO_RX_ONLY      1
#define NOTOMO_C_MPS        299702547.0
#define NOTOMO_PI           3.14159265358979323846
#define NOTOMO_MAX_BANDS    6
#define NOTOMO_MAX_CRS      200
#define NOTOMO_MAX_TAPS     6
#define NOTOMO_MAX_CLUSTERS 8
#define NOTOMO_MAX_DOP_IN   4
#define NOTOMO_MAX_DOPPLER  8
#define NOTOMO_GRID_N       25
#define NOTOMO_LOBO_GRID    28
#define NOTOMO_COH_MIN_ETA  0.45

#define NOTOMO_OK        0
#define NOTOMO_ERR_ARG   (-1)
#define NOTOMO_ERR_MATH  (-2)
#define NOTOMO_ERR_PCI   (-3)
#define NOTOMO_ERR_BUF   (-4)

#define NOTOMO_GTD_UNKNOWN  0
#define NOTOMO_GTD_EDGE     1  /* gamma < -0.25 */
#define NOTOMO_GTD_SPECULAR 2  /* -0.25 <= gamma <= 0.25 */
#define NOTOMO_GTD_CURVED   3  /* 0.25 < gamma <= 0.75 */
#define NOTOMO_GTD_CORNER   4  /* gamma > 0.75 */

typedef struct {
    double tau_ns;
    double rel_db;
} notomo_in_tap_t;

typedef struct {
    double delay_ns;
    double hz;
    double snr_db;
} notomo_in_dop_t;

typedef struct {
    double carrier_hz;
    int pci;
    int n_crs;
    double sinr_db;
    double df_hz[NOTOMO_MAX_CRS];
    double h_re[NOTOMO_MAX_CRS];
    double h_im[NOTOMO_MAX_CRS];
    int n_in_taps;
    notomo_in_tap_t in_taps[NOTOMO_MAX_TAPS];
    int n_in_dop;
    notomo_in_dop_t in_dop[NOTOMO_MAX_DOP_IN];
} notomo_band_in_t;

typedef struct {
    int n_bands;
    double tx_az_deg;
    double tx_dist_m;
    double grid_half_span_m;
    notomo_band_in_t bands[NOTOMO_MAX_BANDS];
} notomo_scene_t;

typedef struct {
    double tau_ns;
    double excess_m;
    double rel_db;
    double gtd_gamma;
    double gtd_r2;
    int gtd_class;
    int bands_active;
} notomo_synth_tap_t;

typedef struct {
    double tau_ns;
    double tau_std_ns;
    double excess_m;
    double rel_db;
    double gtd_gamma;
    int gtd_class;
    int band_hits;
    uint32_t band_mask;
} notomo_cluster_t;

typedef struct {
    double delay_ns;
    double vel_mps;
    double vel_std_mps;
    double raw_hz_span;
    double snr_db;
    int band_hits;
    int velocity_verified;
    int is_fixed_hz_spur;
} notomo_vel_target_t;

typedef struct {
    double half_span_m;
    double tx_az_deg;
    double tx_dist_m;
    double peak_x_m;
    double peak_y_m;
    double peak_val;
    double mean_val;
    double dyn_range_db;
    double cells[NOTOMO_GRID_N * NOTOMO_GRID_N];
} notomo_grid_t;

typedef struct {
    int ok;
    int common_pci;
    int n_bands_used;
    double f_ref_hz;
    double f_min_hz;
    double f_max_hz;
    double span_mhz;
    double rayleigh_single_ns;
    double rayleigh_virt_ns;
    double eta_coh;
    int coherent_locked;
    double los_tau0_ns[NOTOMO_MAX_BANDS];
    int n_synth;
    notomo_synth_tap_t synth[NOTOMO_MAX_TAPS];
    int n_clusters;
    notomo_cluster_t clusters[NOTOMO_MAX_CLUSTERS];
    int n_vel;
    notomo_vel_target_t vel[NOTOMO_MAX_DOPPLER];
    notomo_grid_t grid;
} notomo_report_t;

typedef struct {
    double res_re[NOTOMO_MAX_BANDS][NOTOMO_MAX_CRS];
    double res_im[NOTOMO_MAX_BANDS][NOTOMO_MAX_CRS];
    double work_re[NOTOMO_MAX_BANDS][NOTOMO_MAX_CRS];
    double work_im[NOTOMO_MAX_BANDS][NOTOMO_MAX_CRS];
    float wf_re[NOTOMO_MAX_BANDS][NOTOMO_MAX_CRS];
    float wf_im[NOTOMO_MAX_BANDS][NOTOMO_MAX_CRS];
    float wf_df[NOTOMO_MAX_BANDS][NOTOMO_MAX_CRS];
    double weights[NOTOMO_MAX_BANDS];
    double band_los_ns[NOTOMO_MAX_BANDS];
    double band_used[NOTOMO_MAX_BANDS];
    double a_re[NOTOMO_MAX_TAPS];
    double a_im[NOTOMO_MAX_TAPS];
    double b_re[NOTOMO_MAX_TAPS];
    double b_im[NOTOMO_MAX_TAPS];
    double tau_ns[NOTOMO_MAX_TAPS];
    double lobo_re[NOTOMO_MAX_BANDS][NOTOMO_LOBO_GRID];
    double lobo_im[NOTOMO_MAX_BANDS][NOTOMO_LOBO_GRID];
} notomo_ws_t;

/* Calibration & LOBO coherence gate (src/notomo_calib.c) */
int notomo_anchor_band_los(const notomo_band_in_t *b,
                           double *out_tau0_ns,
                           double *out_res_re,
                           double *out_res_im);
int notomo_prepare_residuals(const notomo_scene_t *scene,
                             const int *band_idx,
                             int n_use,
                             notomo_ws_t *ws,
                             notomo_report_t *rep);
double notomo_lobo_coherence(const notomo_scene_t *scene,
                             const int *band_idx,
                             int n_use,
                             double f_ref_hz,
                             notomo_ws_t *ws);

/* Sparse synthesis & GTD classifier (src/notomo_synth.c) */
int notomo_gtd_classify(double gamma);
const char *notomo_gtd_name(int cls);
void notomo_fit_gtd_linear(const double *f_hz,
                           const double *amp,
                           const double *w,
                           int n,
                           double f_ref_hz,
                           double *out_gamma,
                           double *out_r2);
int notomo_synth_multiband(const notomo_scene_t *scene,
                           const int *band_idx,
                           int n_use,
                           double f_ref_hz,
                           int coherent_mode,
                           notomo_ws_t *ws,
                           notomo_synth_tap_t *out_taps,
                           int *out_n_taps);

/* Multi-band tap consensus, Doppler spur filter & 2D grid (src/notomo_bistatic.c) */
int notomo_fuse_band_taps(const notomo_scene_t *scene,
                          const int *band_idx,
                          int n_use,
                          double f_ref_hz,
                          notomo_cluster_t *out_clusters,
                          int *out_n_clusters);
int notomo_fuse_doppler(const notomo_scene_t *scene,
                        const int *band_idx,
                        int n_use,
                        notomo_vel_target_t *out_vel,
                        int *out_n_vel);
int notomo_backproject_grid(const notomo_cluster_t *clusters,
                            int n_clusters,
                            const notomo_synth_tap_t *synth,
                            int n_synth,
                            double tx_az_deg,
                            double tx_dist_m,
                            double half_span_m,
                            notomo_grid_t *out_grid);

/* Orchestrator & RFC-8259 JSON serializer (src/notomo_json.c) */
int notomo_analyze_scene(const notomo_scene_t *scene,
                         notomo_ws_t *ws,
                         notomo_report_t *out);
int notomo_format_json(const notomo_report_t *r,
                       char *buf,
                       size_t cap,
                       size_t *out_len);

#ifdef __cplusplus
}
#endif

#endif /* NOTOMO_H */
