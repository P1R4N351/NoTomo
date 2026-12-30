/* SPDX-License-Identifier: AGPL-3.0-or-later */
#include "notomo.h"

#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

static void test_bad_inputs(void) {
    static notomo_ws_t ws;
    notomo_scene_t s;
    notomo_report_t r;
    memset(&s, 0, sizeof(s));
    assert(notomo_analyze_scene(NULL, &ws, &r) == NOTOMO_ERR_ARG);
    s.n_bands = 1;
    assert(notomo_analyze_scene(&s, &ws, &r) == NOTOMO_ERR_PCI);
    s.n_bands = 2;
    s.bands[0].carrier_hz = 1937.5e6; s.bands[0].pci = 100;
    s.bands[1].carrier_hz = 2120.0e6; s.bands[1].pci = 200;
    assert(notomo_analyze_scene(&s, &ws, &r) == NOTOMO_ERR_PCI);
    assert(notomo_gtd_classify(-0.5) == NOTOMO_GTD_EDGE);
    assert(notomo_gtd_classify(0.0) == NOTOMO_GTD_SPECULAR);
    assert(notomo_gtd_classify(0.5) == NOTOMO_GTD_CURVED);
    assert(notomo_gtd_classify(1.0) == NOTOMO_GTD_CORNER);
}

static void test_coherent_vs_incoherent(void) {
    static notomo_ws_t ws;
    notomo_scene_t s;
    notomo_report_t r;
    static const double freqs[4] = { 1937.5e6, 2120.0e6, 2605.0e6, 2650.0e6 };
    static const double rru_ph[4] = { 0.0, 1.9, -2.4, 0.8 };
    double f_ref = 0.5 * (1937.5e6 + 2650.0e6);
    memset(&s, 0, sizeof(s));
    s.n_bands = 4; s.tx_az_deg = 35.0; s.tx_dist_m = 420.0; s.grid_half_span_m = 80.0;
    for (int b = 0; b < 4; ++b) {
        s.bands[b].carrier_hz = freqs[b]; s.bands[b].pci = 156;
        s.bands[b].n_crs = 150; s.bands[b].sinr_db = 28.0;
        for (int m = 0; m < 150; ++m) {
            double df = ((double)m - 74.5) * 90000.0;
            double p = -2.0 * NOTOMO_PI * (freqs[b] + df - f_ref) * 32.0e-9;
            s.bands[b].df_hz[m] = df;
            s.bands[b].h_re[m] = 1.0 + 0.25 * cos(p);
            s.bands[b].h_im[m] = 0.25 * sin(p);
        }
    }
    assert(notomo_analyze_scene(&s, &ws, &r) == NOTOMO_OK);
    assert(r.coherent_locked == 1 && r.eta_coh > 0.85 && r.n_synth >= 1);
    assert(fabs(r.synth[0].tau_ns - 32.0) < 0.25);

    /* Inject random inter-band RRU phases -> must drop coherent_locked to 0 */
    for (int b = 0; b < 4; ++b) {
        for (int m = 0; m < 150; ++m) {
            double df = s.bands[b].df_hz[m];
            double p = -2.0 * NOTOMO_PI * (freqs[b] + df - f_ref) * 32.0e-9 + rru_ph[b];
            s.bands[b].h_re[m] = 1.0 + 0.25 * cos(p);
            s.bands[b].h_im[m] = 0.25 * sin(p);
        }
    }
    assert(notomo_analyze_scene(&s, &ws, &r) == NOTOMO_OK);
    assert(r.coherent_locked == 0 && r.eta_coh < 0.45);
}

static void test_json_nonfinite(void) {
    notomo_report_t r;
    char buf[4096];
    size_t n = 0u;
    memset(&r, 0, sizeof(r));
    r.ok = 1; r.common_pci = 156; r.n_bands_used = 4; r.span_mhz = NAN; r.eta_coh = INFINITY;
    assert(notomo_format_json(&r, buf, sizeof(buf), &n) == NOTOMO_OK);
    assert(strstr(buf, "\"span_mhz\":null") != NULL);
    assert(strstr(buf, "\"eta_coh\":null") != NULL);
}

int main(void) {
    test_bad_inputs();
    test_coherent_vs_incoherent();
    test_json_nonfinite();
    printf("contract_test: PASS\n");
    return 0;
}
