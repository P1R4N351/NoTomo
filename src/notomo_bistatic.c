/* SPDX-License-Identifier: AGPL-3.0-or-later */
#include "notomo.h"

#include <math.h>
#include <string.h>

typedef struct {
    double tau_ns;
    double rel_db;
    double f_hz;
    double w;
    int band_pos;
} tap_obs_t;

typedef struct {
    double delay_ns;
    double hz;
    double vel_mps;
    double f_hz;
    double snr_db;
    int band_pos;
} dop_obs_t;

static int collect_tap_obs(const notomo_scene_t *scene,
                           const int *band_idx,
                           int n_use,
                           tap_obs_t *obs,
                           int *used) {
    int n_obs = 0;
    for (int u = 0; u < n_use; ++u) {
        const notomo_band_in_t *b = &scene->bands[band_idx[u]];
        double w = pow(10.0, (b->sinr_db > 30.0 ? 30.0 : b->sinr_db) * 0.05);
        for (int k = 0; k < b->n_in_taps && n_obs < NOTOMO_MAX_BANDS * NOTOMO_MAX_TAPS; ++k) {
            if (b->in_taps[k].tau_ns > 5.0) {
                obs[n_obs].tau_ns = b->in_taps[k].tau_ns;
                obs[n_obs].rel_db = b->in_taps[k].rel_db;
                obs[n_obs].f_hz = b->carrier_hz;
                obs[n_obs].w = (w > 0.1) ? w : 0.1;
                obs[n_obs].band_pos = u;
                used[n_obs] = 0;
                n_obs += 1;
            }
        }
    }
    return n_obs;
}

int notomo_fuse_band_taps(const notomo_scene_t *scene,
                          const int *band_idx,
                          int n_use,
                          double f_ref_hz,
                          notomo_cluster_t *out_clusters,
                          int *out_n_clusters) {
    tap_obs_t obs[NOTOMO_MAX_BANDS * NOTOMO_MAX_TAPS];
    int used[NOTOMO_MAX_BANDS * NOTOMO_MAX_TAPS];
    int n_obs = collect_tap_obs(scene, band_idx, n_use, obs, used);
    int nc = 0;
    *out_n_clusters = 0;
    for (int i = 0; i < n_obs && nc < NOTOMO_MAX_CLUSTERS; ++i) {
        double sw = 0.0, st = 0.0, sdb = 0.0, var = 0.0, g = 0.0, r2 = 0.0;
        double f_arr[NOTOMO_MAX_BANDS], a_arr[NOTOMO_MAX_BANDS], w_arr[NOTOMO_MAX_BANDS];
        uint32_t mask = 0u;
        int hits = 0;
        if (used[i]) { continue; }
        for (int j = i; j < n_obs; ++j) {
            if (!used[j] && fabs(obs[j].tau_ns - obs[i].tau_ns) <= 12.0) {
                used[j] = 1;
                sw += obs[j].w; st += obs[j].w * obs[j].tau_ns; sdb += obs[j].w * obs[j].rel_db;
                if ((mask & (1u << (unsigned)obs[j].band_pos)) == 0u && hits < NOTOMO_MAX_BANDS) {
                    mask |= (1u << (unsigned)obs[j].band_pos);
                    f_arr[hits] = obs[j].f_hz;
                    a_arr[hits] = pow(10.0, obs[j].rel_db / 20.0);
                    w_arr[hits] = obs[j].w;
                    hits += 1;
                }
            }
        }
        st /= sw;
        for (int j = 0; j < n_obs; ++j) {
            if (used[j] && (mask & (1u << (unsigned)obs[j].band_pos)) != 0u &&
                fabs(obs[j].tau_ns - st) <= 15.0) {
                double d = obs[j].tau_ns - st;
                var += obs[j].w * d * d;
            }
        }
        notomo_fit_gtd_linear(f_arr, a_arr, w_arr, hits, f_ref_hz, &g, &r2);
        out_clusters[nc].tau_ns = st;
        out_clusters[nc].tau_std_ns = sqrt(var / sw);
        out_clusters[nc].excess_m = st * 1.0e-9 * NOTOMO_C_MPS;
        out_clusters[nc].rel_db = sdb / sw;
        out_clusters[nc].gtd_gamma = g;
        out_clusters[nc].gtd_class = notomo_gtd_classify(g);
        out_clusters[nc].band_hits = hits;
        out_clusters[nc].band_mask = mask;
        nc += 1;
    }
    *out_n_clusters = nc;
    return NOTOMO_OK;
}

static int collect_dop_obs(const notomo_scene_t *scene,
                           const int *band_idx,
                           int n_use,
                           dop_obs_t *obs,
                           int *used) {
    int n_obs = 0;
    for (int u = 0; u < n_use; ++u) {
        const notomo_band_in_t *b = &scene->bands[band_idx[u]];
        for (int k = 0; k < b->n_in_dop && n_obs < NOTOMO_MAX_BANDS * NOTOMO_MAX_DOP_IN; ++k) {
            obs[n_obs].delay_ns = b->in_dop[k].delay_ns;
            obs[n_obs].hz = b->in_dop[k].hz;
            obs[n_obs].vel_mps = -(NOTOMO_C_MPS * b->in_dop[k].hz) / b->carrier_hz;
            obs[n_obs].f_hz = b->carrier_hz;
            obs[n_obs].snr_db = b->in_dop[k].snr_db;
            obs[n_obs].band_pos = u;
            used[n_obs] = 0;
            n_obs += 1;
        }
    }
    return n_obs;
}

int notomo_fuse_doppler(const notomo_scene_t *scene,
                        const int *band_idx,
                        int n_use,
                        notomo_vel_target_t *out_vel,
                        int *out_n_vel) {
    dop_obs_t obs[NOTOMO_MAX_BANDS * NOTOMO_MAX_DOP_IN];
    int used[NOTOMO_MAX_BANDS * NOTOMO_MAX_DOP_IN];
    int n_obs = collect_dop_obs(scene, band_idx, n_use, obs, used);
    int nv = 0;
    *out_n_vel = 0;
    for (int i = 0; i < n_obs && nv < NOTOMO_MAX_DOPPLER; ++i) {
        double dsum = 0.0, vsum = 0.0, v2sum = 0.0, ssum = 0.0;
        double fmin = 1.0e30, fmax = 0.0, hmin = 1.0e30, hmax = -1.0e30, habs_sum = 0.0;
        uint32_t mask = 0u;
        int hits = 0, members = 0;
        if (used[i]) { continue; }
        for (int j = i; j < n_obs; ++j) {
            if (!used[j] && fabs(obs[j].delay_ns - obs[i].delay_ns) <= 45.0) {
                double ahz = fabs(obs[j].hz);
                used[j] = 1; dsum += obs[j].delay_ns; vsum += obs[j].vel_mps;
                v2sum += obs[j].vel_mps * obs[j].vel_mps; ssum += obs[j].snr_db;
                if (obs[j].f_hz < fmin) { fmin = obs[j].f_hz; }
                if (obs[j].f_hz > fmax) { fmax = obs[j].f_hz; }
                if (ahz < hmin) { hmin = ahz; }
                if (ahz > hmax) { hmax = ahz; }
                habs_sum += ahz; members += 1;
                if ((mask & (1u << (unsigned)obs[j].band_pos)) == 0u) {
                    mask |= (1u << (unsigned)obs[j].band_pos); hits += 1;
                }
            }
        }
        double vm = vsum / (double)members;
        double vvar = (v2sum / (double)members) - vm * vm;
        double vstd = (vvar > 0.0) ? sqrt(vvar) : 0.0;
        double hspan = (members > 1) ? (hmax - hmin) : 0.0;
        double hmean = habs_sum / (double)members;
        int is_spur = (hits >= 2 && (fmax - fmin) >= 400.0e6 && hmean >= 2.0 && hspan < 0.20) ? 1 : 0;
        int v_ok = (!is_spur && hits >= 2 && vstd <= (0.25 * fabs(vm) + 0.03)) ? 1 : 0;
        out_vel[nv].delay_ns = dsum / (double)members;
        out_vel[nv].vel_mps = vm;
        out_vel[nv].vel_std_mps = vstd;
        out_vel[nv].raw_hz_span = hspan;
        out_vel[nv].snr_db = ssum / (double)members;
        out_vel[nv].band_hits = hits;
        out_vel[nv].is_fixed_hz_spur = is_spur;
        out_vel[nv].velocity_verified = v_ok;
        nv += 1;
    }
    *out_n_vel = nv;
    return NOTOMO_OK;
}

int notomo_backproject_grid(const notomo_cluster_t *clusters,
                            int n_clusters,
                            const notomo_synth_tap_t *synth,
                            int n_synth,
                            double tx_az_deg,
                            double tx_dist_m,
                            double half_span_m,
                            notomo_grid_t *out_grid) {
    double az = tx_az_deg * (NOTOMO_PI / 180.0);
    double ux = cos(az), uy = sin(az);
    double tx_x = tx_dist_m * ux, tx_y = tx_dist_m * uy;
    double step = (2.0 * half_span_m) / (double)(NOTOMO_GRID_N - 1);
    double peak = -1.0, sum = 0.0, px = 0.0, py = 0.0;
    const double sigma_m = 4.5;
    memset(out_grid, 0, sizeof(*out_grid));
    out_grid->half_span_m = half_span_m;
    out_grid->tx_az_deg = tx_az_deg;
    out_grid->tx_dist_m = tx_dist_m;
    for (int iy = 0; iy < NOTOMO_GRID_N; ++iy) {
        double y = -half_span_m + (double)iy * step;
        for (int ix = 0; ix < NOTOMO_GRID_N; ++ix) {
            double x = -half_span_m + (double)ix * step;
            double dr = (tx_dist_m > 0.0)
                            ? (hypot(x, y) + hypot(x - tx_x, y - tx_y) - tx_dist_m)
                            : (hypot(x, y) - (x * ux + y * uy));
            double val = 0.0;
            for (int c = 0; c < n_clusters; ++c) {
                double e = dr - clusters[c].excess_m;
                double w = (double)clusters[c].band_hits * pow(10.0, clusters[c].rel_db / 20.0);
                val += w * exp(-(e * e) / (2.0 * sigma_m * sigma_m));
            }
            for (int s = 0; s < n_synth; ++s) {
                double e = dr - synth[s].excess_m;
                double w = (double)synth[s].bands_active * pow(10.0, synth[s].rel_db / 20.0);
                val += w * exp(-(e * e) / (2.0 * sigma_m * sigma_m));
            }
            out_grid->cells[iy * NOTOMO_GRID_N + ix] = val;
            sum += val;
            if (val > peak) { peak = val; px = x; py = y; }
        }
    }
    out_grid->peak_x_m = px;
    out_grid->peak_y_m = py;
    out_grid->peak_val = (peak > 0.0) ? peak : 0.0;
    out_grid->mean_val = sum / (double)(NOTOMO_GRID_N * NOTOMO_GRID_N);
    out_grid->dyn_range_db = (out_grid->peak_val > 1.0e-12 && out_grid->mean_val > 1.0e-12)
                                 ? (20.0 * log10(out_grid->peak_val / out_grid->mean_val))
                                 : 0.0;
    return NOTOMO_OK;
}
