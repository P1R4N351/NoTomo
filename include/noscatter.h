/* SPDX-License-Identifier: AGPL-3.0-or-later */
/* NoScatter v1.0.0: Receive-only 100 Hz (10.24 s, 1,024-frame) wideband
 * 18 MHz dual-port cellular micro-Doppler spectrograph, cross-port
 * polarization-Doppler interferometer, and sub-Rayleigh FB-ESPRIT + RELAX
 * multipath tomograph for bare ESP32-S3. Zero heap in src/, 0 B .data/.bss. */
#ifndef NOSCATTER_H
#define NOSCATTER_H

#include "novsa.h"

#ifdef __cplusplus
extern "C" {
#endif

#define NOSCATTER_RX_ONLY     1
#define NOSCATTER_VERSION     "1.0.1"
#define NOSCATTER_N_FRAMES    1024
#define NOSCATTER_MAX_CRS     (2 * NOVSA_MAX_PRB)
#define NOSCATTER_BURST_LEN   4608
#define NOSCATTER_CIR_NFFT    2048
#define NOSCATTER_DD_NFFT     256
#define NOSCATTER_DD_BINS     48
#define NOSCATTER_DD_PRE_BINS 4
#define NOSCATTER_DD_NOISE_LO 32
#define NOSCATTER_MAX_PORTS   2
#define NOSCATTER_ESPRIT_L    24
#define NOSCATTER_MAX_TAPS    6
#define NOSCATTER_STFT_WIN    128
#define NOSCATTER_STFT_HOP    32
#define NOSCATTER_STFT_SLICES 29
#define NOSCATTER_MAX_TRACKS  4
#define NOSCATTER_MAX_BANDS   4

typedef struct {
	float tau_ns;
	float dist_m;
	float rel_db;
} noscatter_tap_t;

typedef struct {
	float           pdp_floor_db;
	float           tau_rms_ns;
	int             n_taps_ifft;
	noscatter_tap_t ifft_taps[NOSCATTER_MAX_TAPS];
	int             p_mdl;
	float           eig_top[NOSCATTER_MAX_TAPS];
	int             n_taps_relax;
	noscatter_tap_t relax_taps[NOSCATTER_MAX_TAPS];
	float           min_sep_ns;
	float           resid_db;
} noscatter_sr_t;

typedef struct {
	float k_dd_ratio_db;
	float k_dd_phase_db;
	float nu_rms_ratio_hz;
	float nu_rms_phase_hz;
	bool  dyn_ratio_det;
	float dyn_ratio_hz;
	float dyn_ratio_ns;
	float dyn_ratio_snr_db;
	bool  dyn_phase_det;
	float dyn_phase_hz;
	float dyn_phase_ns;
	float dyn_phase_snr_db;
	float rho_1s;
	float rho_2s;
	float rho_5s;
	float rho_8s;
	float tc_50_s;
	bool  xport_det;
	float xport_hz;
	float xport_ns;
	float xport_snr_db;
	float xport_p0_snr_db;
	float xport_p1_snr_db;
	float xport_amp_db;
	float xport_phase_deg;
} noscatter_dd_t;

typedef struct {
	float t_s;
	float peak_hz;
	float peak_snr_db;
	float best_d_ns;
} noscatter_slice_t;

typedef struct {
	float t_start_s;
	float t_end_s;
	float dur_s;
	float nu_mean_hz;
	float nu_slope_hz_s;
	float peak_snr_db;
	float delay_ns;
} noscatter_track_t;

typedef struct {
	bool              ok;
	uint32_t          carrier_khz;
	int               pci;
	int               nprb;
	int               ports;
	bool              tdd;
	int               gain;
	int32_t           corr_ppb;
	int               n_frames;
	int               n_valid;
	float             valid_pct;
	float             cap_ms;
	float             dsp_ms_avg;
	float             dsp_ms_max;
	float             sinr_db;
	float             sym0_rms_ns;
	float             align_rms_ns;
	float             lo_ph_rms_rad;
	float             los_gain_cv;
	noscatter_sr_t    sr;
	noscatter_dd_t    dd;
	int               n_slices;
	noscatter_slice_t slices[NOSCATTER_STFT_SLICES];
	int               n_tracks;
	noscatter_track_t tracks[NOSCATTER_MAX_TRACKS];
} noscatter_band_res_t;

typedef struct {
	bool       ready;
	novsa_ws_t lte_ws;
	float      h_re[NOSCATTER_MAX_PORTS][NOSCATTER_N_FRAMES][NOSCATTER_MAX_CRS];
	float      h_im[NOSCATTER_MAX_PORTS][NOSCATTER_N_FRAMES][NOSCATTER_MAX_CRS];
	float      cir_ratio_re[NOSCATTER_MAX_PORTS][NOSCATTER_DD_BINS][NOSCATTER_N_FRAMES];
	float      cir_ratio_im[NOSCATTER_MAX_PORTS][NOSCATTER_DD_BINS][NOSCATTER_N_FRAMES];
	float      s0_buf[2 * NOSCATTER_N_FRAMES];
	float      s1_buf[2 * NOSCATTER_N_FRAMES];
	float      stft_buf[2 * NOSCATTER_STFT_WIN];
	float      raw_c0_re[NOSCATTER_MAX_PORTS][NOSCATTER_N_FRAMES];
	float      raw_c0_im[NOSCATTER_MAX_PORTS][NOSCATTER_N_FRAMES];
	float      los_mag[NOSCATTER_MAX_PORTS][NOSCATTER_N_FRAMES];
	float      los_med[NOSCATTER_MAX_PORTS];
	uint8_t    frame_ok[NOSCATTER_N_FRAMES];
	float      frame_sinr_db[NOSCATTER_N_FRAMES];
	float      frame_sym0_ns[NOSCATTER_N_FRAMES];
	float      post_align_dt_ns[NOSCATTER_N_FRAMES];
	float      h_avg_re[NOSCATTER_MAX_CRS];
	float      h_avg_im[NOSCATTER_MAX_CRS];
	float      pdp_avg[NOSCATTER_CIR_NFFT];
	float      ref_h0_re[NOSCATTER_MAX_CRS];
	float      ref_h0_im[NOSCATTER_MAX_CRS];
	float      tmp_h0_re[NOSCATTER_MAX_CRS];
	float      tmp_h0_im[NOSCATTER_MAX_CRS];
	float      sort_tmp[NOSCATTER_N_FRAMES];
	float      esprit_r_re[NOSCATTER_ESPRIT_L * NOSCATTER_ESPRIT_L];
	float      esprit_r_im[NOSCATTER_ESPRIT_L * NOSCATTER_ESPRIT_L];
	float      relax_fm[NOSCATTER_MAX_CRS];
	float      relax_r_re[NOSCATTER_MAX_CRS];
	float      relax_r_im[NOSCATTER_MAX_CRS];
	float      relax_t_re[NOSCATTER_MAX_CRS];
	float      relax_t_im[NOSCATTER_MAX_CRS];
} noscatter_ws_t;

/* Shared PHY helpers (noscatter_phy.c). */
double noscatter_crs_sc_hz(int k_log, int nprb);
int    noscatter_crs_shift(int l, int port, int pci);
void   noscatter_ws_init(noscatter_ws_t *ws);
void   noscatter_band_reset(noscatter_ws_t *ws);
int    noscatter_prelock_40m(noscatter_ws_t *ws, const int16_t *iq40, int n_samp,
			     const novsa_cell_t *cell, double lead_40m,
			     double *sym0_out, float *cfo_out, float *sinr_out);
int    noscatter_ingest_stream_frame(noscatter_ws_t *ws, int frame_idx,
				     const int16_t *iq40, int n_samp,
				     const novsa_cell_t *cell, double lead_40m,
				     float cfo_hz, double *dt_nudge_40m);
int    noscatter_align_frames(noscatter_ws_t *ws, const novsa_cell_t *cell,
			      int n_frames, noscatter_band_res_t *out);

/* Delay-Doppler, ablation, cross-port & STFT (noscatter_dd.c). */
void   noscatter_run_dd(noscatter_ws_t *ws, const novsa_cell_t *cell,
			int n_frames, double frame_dt_s,
			noscatter_band_res_t *out);

/* Super-resolution FB-ESPRIT + RELAX & JSON serializer (noscatter_sr.c). */
void   noscatter_run_sr(noscatter_ws_t *ws, const novsa_cell_t *cell,
			noscatter_sr_t *sr);
int    noscatter_analyze_band(noscatter_ws_t *ws, const novsa_cell_t *cell,
			      uint32_t carrier_khz, int n_frames,
			      double frame_dt_s, noscatter_band_res_t *out);
int    noscatter_format_band_json(const noscatter_band_res_t *r,
				  char *buf, int max_len);

#ifdef __cplusplus
}
#endif

#endif /* NOSCATTER_H */
