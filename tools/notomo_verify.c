/* SPDX-License-Identifier: AGPL-3.0-or-later */
#include "notomo.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void build_4band_scene(notomo_scene_t *s, int incoherent_rru, int add_scatter) {
    static const double freqs[4] = { 1937.5e6, 2120.0e6, 2605.0e6, 2650.0e6 };
    static const int n_crs[4] = { 150, 200, 200, 200 };
    static const double lo_ph[4] = { 1.35, -2.10, 0.72, -1.55 };
    static const double t_win[4] = { -32.4, 41.8, -17.2, 28.5 };
    static const double gain[4] = { 1.4, 0.7, 1.9, 1.1 };
    static const double rru_ph[4] = { 0.0, 1.9, -2.4, 0.8 };
    double f_ref = 0.5 * (1937.5e6 + 2650.0e6);
    memset(s, 0, sizeof(*s));
    s->n_bands = 4;
    s->tx_az_deg = 35.0;
    s->tx_dist_m = 420.0;
    s->grid_half_span_m = 80.0;
    for (int b = 0; b < 4; ++b) {
        notomo_band_in_t *bd = &s->bands[b];
        bd->carrier_hz = freqs[b];
        bd->pci = 156;
        bd->n_crs = n_crs[b];
        bd->sinr_db = 28.0;
        for (int m = 0; m < bd->n_crs; ++m) {
            double df = ((double)m - 0.5 * (double)(bd->n_crs - 1)) * 90000.0;
            double hr = 1.0, hi = 0.0;
            bd->df_hz[m] = df;
            if (add_scatter) {
                double f_tot = freqs[b] + df;
                double phi_rru = incoherent_rru ? rru_ph[b] : 0.0;
                /* Tap 1: 32.00 ns, edge diffraction gamma = -0.5, -12 dB @ f_ref */
                double a1 = 0.25 * pow(freqs[b] / f_ref, -0.5);
                double p1 = -2.0 * NOTOMO_PI * (f_tot - f_ref) * 32.0e-9 + phi_rru;
                /* Tap 2: 36.50 ns (delta = 4.50 ns = 1.35 m!), corner gamma = +1.0, -13 dB @ f_ref */
                double a2 = 0.22 * pow(freqs[b] / f_ref, 1.0);
                double p2 = -2.0 * NOTOMO_PI * (f_tot - f_ref) * 36.5e-9 + phi_rru * 1.3;
                hr += a1 * cos(p1) + a2 * cos(p2);
                hi += a1 * sin(p1) + a2 * sin(p2);
            }
            /* Corrupt by random LO phase, RF gain, and FFT trigger offset t_win. */
            double trig = lo_ph[b] - 2.0 * NOTOMO_PI * df * (t_win[b] * 1.0e-9);
            double ct = cos(trig), st = sin(trig);
            bd->h_re[m] = gain[b] * (hr * ct - hi * st);
            bd->h_im[m] = gain[b] * (hr * st + hi * ct);
        }
    }
}

static int run_and_print(const notomo_scene_t *s) {
    static notomo_ws_t ws;
    notomo_report_t rep;
    char buf[8192];
    size_t n = 0u;
    if (notomo_analyze_scene(s, &ws, &rep) != NOTOMO_OK) { return 1; }
    if (notomo_format_json(&rep, buf, sizeof(buf), &n) != NOTOMO_OK) { return 1; }
    printf("%s\n", buf);
    return 0;
}

static int cmd_spur_filter(void) {
    static const double freqs[4] = { 1937.5e6, 2120.0e6, 2605.0e6, 2650.0e6 };
    notomo_scene_t s;
    build_4band_scene(&s, 0, 0);
    for (int b = 0; b < 4; ++b) {
        s.bands[b].n_crs = 0;
        s.bands[b].n_in_dop = 2;
        /* True walking human at +1.40 m/s receding (nu = -v*f/c) at 85 ns */
        s.bands[b].in_dop[0].delay_ns = 85.0;
        s.bands[b].in_dop[0].hz = -(1.40 * freqs[b]) / NOTOMO_C_MPS;
        s.bands[b].in_dop[0].snr_db = 24.0;
        /* Fixed 12.50 Hz clock/fan spur at 300 ns across all 4 bands */
        s.bands[b].in_dop[1].delay_ns = 300.0;
        s.bands[b].in_dop[1].hz = 12.50;
        s.bands[b].in_dop[1].snr_db = 20.0;
    }
    return run_and_print(&s);
}

static int cmd_zlab_replay(void) {
    /* Exact empirical values from data/zlab_pci156_seq00053.json (PCI 156, Z-Lab) */
    notomo_scene_t s;
    memset(&s, 0, sizeof(s));
    s.n_bands = 4; s.tx_az_deg = 35.0; s.tx_dist_m = 420.0; s.grid_half_span_m = 80.0;

    /* Band 0: 2120.0 MHz */
    s.bands[0].carrier_hz = 2120.0e6; s.bands[0].pci = 156; s.bands[0].sinr_db = 10.60;
    s.bands[0].n_in_taps = 2;
    s.bands[0].in_taps[0] = (notomo_in_tap_t){ 58.10, -15.34 };
    s.bands[0].in_taps[1] = (notomo_in_tap_t){ 219.29, -22.95 };
    s.bands[0].n_in_dop = 1;
    s.bands[0].in_dop[0] = (notomo_in_dop_t){ 130.21, 0.781, 24.46 };

    /* Band 1: 1937.5 MHz */
    s.bands[1].carrier_hz = 1937.5e6; s.bands[1].pci = 156; s.bands[1].sinr_db = 13.84;
    s.bands[1].n_in_taps = 1;
    s.bands[1].in_taps[0] = (notomo_in_tap_t){ 155.96, -23.89 };
    s.bands[1].n_in_dop = 1;
    s.bands[1].in_dop[0] = (notomo_in_dop_t){ 390.62, 0.488, 30.28 };

    /* Band 2: 2605.0 MHz */
    s.bands[2].carrier_hz = 2605.0e6; s.bands[2].pci = 156; s.bands[2].sinr_db = 11.47;
    s.bands[2].n_in_taps = 5;
    s.bands[2].in_taps[0] = (notomo_in_tap_t){ 30.55, -10.96 };
    s.bands[2].in_taps[1] = (notomo_in_tap_t){ 155.33, -14.84 };
    s.bands[2].in_taps[2] = (notomo_in_tap_t){ 261.98, -14.60 };
    s.bands[2].in_taps[3] = (notomo_in_tap_t){ 292.47, -13.60 };
    s.bands[2].in_taps[4] = (notomo_in_tap_t){ 400.56, -16.13 };
    s.bands[2].n_in_dop = 1;
    s.bands[2].in_dop[0] = (notomo_in_dop_t){ 217.01, -0.488, 36.19 };

    /* Band 3: 2650.0 MHz */
    s.bands[3].carrier_hz = 2650.0e6; s.bands[3].pci = 156; s.bands[3].sinr_db = 11.29;
    s.bands[3].n_in_taps = 2;
    s.bands[3].in_taps[0] = (notomo_in_tap_t){ 16.81, -0.07 };
    s.bands[3].in_taps[1] = (notomo_in_tap_t){ 192.06, -17.84 };
    s.bands[3].n_in_dop = 1;
    s.bands[3].in_dop[0] = (notomo_in_dop_t){ 217.01, 0.586, 34.67 };

    return run_and_print(&s);
}

static int cmd_grid_check(double tx_az_deg, double tx_dist_m, double excess_m) {
    notomo_cluster_t cl;
    notomo_grid_t g;
    memset(&cl, 0, sizeof(cl));
    cl.tau_ns = excess_m / (NOTOMO_C_MPS * 1.0e-9);
    cl.excess_m = excess_m;
    cl.rel_db = -10.0;
    cl.band_hits = 3;
    if (notomo_backproject_grid(&cl, 1, NULL, 0, tx_az_deg, tx_dist_m, 60.0, &g) != NOTOMO_OK) {
        return 1;
    }
    printf("{\"peak_x_m\":%.3f,\"peak_y_m\":%.3f,\"dyn_range_db\":%.3f}\n",
           g.peak_x_m, g.peak_y_m, g.dyn_range_db);
    return 0;
}

static int cmd_json_nonfinite(void) {
    notomo_report_t r;
    char buf[4096];
    size_t n = 0u;
    memset(&r, 0, sizeof(r));
    r.ok = 1; r.common_pci = 156; r.n_bands_used = 4;
    r.span_mhz = NAN; r.eta_coh = INFINITY; r.grid.dyn_range_db = -INFINITY;
    if (notomo_format_json(&r, buf, sizeof(buf), &n) != NOTOMO_OK) { return 1; }
    printf("%s\n", buf);
    return 0;
}

int main(int argc, char **argv) {
    notomo_scene_t s;
    if (argc < 2) { fprintf(stderr, "notomo_verify v%s\n", NOTOMO_VERSION); return 2; }
    if (strcmp(argv[1], "coherent-sim") == 0) { build_4band_scene(&s, 0, 1); return run_and_print(&s); }
    if (strcmp(argv[1], "incoherent-gate") == 0) { build_4band_scene(&s, 1, 1); return run_and_print(&s); }
    if (strcmp(argv[1], "spur-filter") == 0) { return cmd_spur_filter(); }
    if (strcmp(argv[1], "zlab-replay") == 0) { return cmd_zlab_replay(); }
    if (strcmp(argv[1], "grid-check") == 0 && argc == 5) {
        return cmd_grid_check(strtod(argv[2], NULL), strtod(argv[3], NULL), strtod(argv[4], NULL));
    }
    if (strcmp(argv[1], "json-nonfinite") == 0) { return cmd_json_nonfinite(); }
    fprintf(stderr, "unknown subcommand: %s\n", argv[1]);
    return 2;
}
