/* SPDX-License-Identifier: AGPL-3.0-or-later */
/* NoScatter v1.0.0: Gain+phase complex-ratio Delay-Doppler ablation,
 * cross-port S1*conj(S0) polarization-Doppler interferometer, multi-lag
 * temporal coherence, and 29-slice STFT micro-Doppler tracker.
 * Zero heap, 0 B .data/.bss. */
#include "noscatter.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#define NS_TWO_PI 6.28318530717958647692
#define NS_RAD2DEG 57.2957795130823208768f

static int find_pk256(noscatter_ws_t *ws, int nprb, int n_frames)
{
	const int n_crs = 2 * nprb;
	float avg[NOSCATTER_DD_NFFT] = { 0.0f };
	for (int k = 0; k < n_frames; k++) {
		if (!ws->frame_ok[k]) continue;
		memset(ws->lte_ws.scratch, 0, 2U * NOSCATTER_DD_NFFT * sizeof(float));
		for (int m = 0; m < n_crs; m++) {
			const float w = 0.5f * (1.0f - cosf((float)(NS_TWO_PI * (double)m / (double)(n_crs - 1))));
			const int db = (m < nprb) ? (NOSCATTER_DD_NFFT - nprb + m) : (m - nprb);
			ws->lte_ws.scratch[2 * db] = w * ws->h_re[0][k][m];
			ws->lte_ws.scratch[2 * db + 1] = w * ws->h_im[0][k][m];
		}
		novsa_fft_radix2(ws->lte_ws.scratch, NOSCATTER_DD_NFFT, 1);
		for (int i = 0; i < NOSCATTER_DD_NFFT; i++) {
			const float re = ws->lte_ws.scratch[2 * i], im = ws->lte_ws.scratch[2 * i + 1];
			avg[i] += re * re + im * im;
		}
	}
	int pk = 0;
	float pke = -1.0f;
	for (int i = 0; i < NOSCATTER_DD_NFFT; i++) {
		if (avg[i] > pke) { pke = avg[i]; pk = i; }
	}
	return pk;
}

static void fill_port_ratio(noscatter_ws_t *ws, const novsa_cell_t *cell,
			    int port, int n_frames, int pk256)
{
	const int n_crs = 2 * cell->nprb;
	const double df10 = (double)(noscatter_crs_shift(0, port, cell->pci) -
				     noscatter_crs_shift(0, 0, cell->pci)) * 15000.0;
	const double dbin_s = 1.0 / ((double)NOSCATTER_DD_NFFT * 90000.0);
	for (int k = 0; k < n_frames; k++) {
		if (!ws->frame_ok[k]) continue;
		memset(ws->lte_ws.scratch, 0, 2U * NOSCATTER_DD_NFFT * sizeof(float));
		for (int m = 0; m < n_crs; m++) {
			const float w = 0.5f * (1.0f - cosf((float)(NS_TWO_PI * (double)m / (double)(n_crs - 1))));
			const int db = (m < cell->nprb) ? (NOSCATTER_DD_NFFT - cell->nprb + m) : (m - cell->nprb);
			ws->lte_ws.scratch[2 * db] = w * ws->h_re[port][k][m];
			ws->lte_ws.scratch[2 * db + 1] = w * ws->h_im[port][k][m];
		}
		novsa_fft_radix2(ws->lte_ws.scratch, NOSCATTER_DD_NFFT, 1);
		const float cr = ws->lte_ws.scratch[2 * pk256];
		const float ci = ws->lte_ws.scratch[2 * pk256 + 1];
		const float mag2 = fmaxf(cr * cr + ci * ci, 1e-18f);
		ws->raw_c0_re[port][k] = cr;
		ws->raw_c0_im[port][k] = ci;
		ws->los_mag[port][k] = sqrtf(mag2);
		for (int d = 0; d < NOSCATTER_DD_BINS; d++) {
			const int idx = (pk256 - NOSCATTER_DD_PRE_BINS + d + NOSCATTER_DD_NFFT) &
					(NOSCATTER_DD_NFFT - 1);
			const float xr = ws->lte_ws.scratch[2 * idx];
			const float xi = ws->lte_ws.scratch[2 * idx + 1];
			float qr = (xr * cr + xi * ci) / mag2;
			float qi = (xi * cr - xr * ci) / mag2;
			if (port == 1 && df10 != 0.0) {
				const double phi = NS_TWO_PI * df10 * ((double)(d - NOSCATTER_DD_PRE_BINS) * dbin_s);
				const float cp = (float)cos(phi), sp = (float)sin(phi);
				const float tr = qr * cp - qi * sp;
				qi = qr * sp + qi * cp;
				qr = tr;
			}
			ws->cir_ratio_re[port][d][k] = qr;
			ws->cir_ratio_im[port][d][k] = qi;
		}
	}
}

static void interp_port_gaps(noscatter_ws_t *ws, int port, int n_frames)
{
	int first = -1, last = -1;
	for (int k = 0; k < n_frames; k++) {
		if (ws->frame_ok[k]) {
			if (first < 0) first = k;
			last = k;
		}
	}
	if (first < 0) return;
	int prev = first;
	for (int k = 0; k < n_frames; k++) {
		if (ws->frame_ok[k]) { prev = k; continue; }
		if (k < first) {
			for (int d = 0; d < NOSCATTER_DD_BINS; d++) {
				ws->cir_ratio_re[port][d][k] = ws->cir_ratio_re[port][d][first];
				ws->cir_ratio_im[port][d][k] = ws->cir_ratio_im[port][d][first];
			}
			ws->los_mag[port][k] = ws->los_mag[port][first];
			continue;
		}
		if (k > last) {
			for (int d = 0; d < NOSCATTER_DD_BINS; d++) {
				ws->cir_ratio_re[port][d][k] = ws->cir_ratio_re[port][d][last];
				ws->cir_ratio_im[port][d][k] = ws->cir_ratio_im[port][d][last];
			}
			ws->los_mag[port][k] = ws->los_mag[port][last];
			continue;
		}
		int nxt = last;
		for (int j = k + 1; j <= last; j++) {
			if (ws->frame_ok[j]) { nxt = j; break; }
		}
		const float alpha = (float)(k - prev) / (float)(nxt - prev);
		for (int d = 0; d < NOSCATTER_DD_BINS; d++) {
			ws->cir_ratio_re[port][d][k] = (1.0f - alpha) * ws->cir_ratio_re[port][d][prev] +
						       alpha * ws->cir_ratio_re[port][d][nxt];
			ws->cir_ratio_im[port][d][k] = (1.0f - alpha) * ws->cir_ratio_im[port][d][prev] +
						       alpha * ws->cir_ratio_im[port][d][nxt];
		}
		ws->los_mag[port][k] = (1.0f - alpha) * ws->los_mag[port][prev] +
				       alpha * ws->los_mag[port][nxt];
	}
}

static void fft_doppler_bin(noscatter_ws_t *ws, int port, int d,
			    int n_frames, bool phase_only, float g_med,
			    float *out_buf)
{
	memset(out_buf, 0, 2U * NOSCATTER_N_FRAMES * sizeof(float));
	const float inv_g = (g_med > 1e-12f) ? (1.0f / g_med) : 1.0f;
	for (int k = 0; k < n_frames; k++) {
		const float w = 0.5f * (1.0f - cosf((float)(NS_TWO_PI * (double)k / (double)n_frames)));
		const float sc = phase_only ? (w * ws->los_mag[port][k] * inv_g) : w;
		out_buf[2 * k] = sc * ws->cir_ratio_re[port][d][k];
		out_buf[2 * k + 1] = sc * ws->cir_ratio_im[port][d][k];
	}
	novsa_fft_radix2(out_buf, NOSCATTER_N_FRAMES, -1);
}

static float port_los_median(noscatter_ws_t *ws, int port, int n_frames)
{
	int nv = 0;
	for (int k = 0; k < n_frames; k++) {
		if (ws->frame_ok[k]) ws->sort_tmp[nv++] = ws->los_mag[port][k];
	}
	for (int i = 1; i < nv; i++) {
		const float key = ws->sort_tmp[i];
		int j = i - 1;
		for (; j >= 0 && ws->sort_tmp[j] > key; j--) ws->sort_tmp[j + 1] = ws->sort_tmp[j];
		ws->sort_tmp[j + 1] = key;
	}
	if (nv <= 0) return 1.0f;
	return (nv & 1) ? ws->sort_tmp[nv / 2] :
		0.5f * (ws->sort_tmp[nv / 2 - 1] + ws->sort_tmp[nv / 2]);
}

static void estimate_dd_noise(noscatter_ws_t *ws, int ports, int n_frames,
			      bool phase_only, float g0, float g1,
			      float *n0_out, float *n1_out, float *nx_out)
{
	double s0 = 0.0, s1 = 0.0, sx = 0.0;
	int cnt = 0;
	for (int d = NOSCATTER_DD_NOISE_LO; d < NOSCATTER_DD_BINS; d++) {
		fft_doppler_bin(ws, 0, d, n_frames, phase_only, g0, ws->s0_buf);
		if (ports >= 2) fft_doppler_bin(ws, 1, d, n_frames, phase_only, g1, ws->s1_buf);
		for (int v = 128; v <= 448; v++) {
			const int ip = v, in = NOSCATTER_N_FRAMES - v;
			const float a0 = ws->s0_buf[2 * ip], b0 = ws->s0_buf[2 * ip + 1];
			const float c0 = ws->s0_buf[2 * in], d0 = ws->s0_buf[2 * in + 1];
			s0 += (double)a0 * a0 + b0 * b0 + (double)c0 * c0 + d0 * d0;
			if (ports >= 2) {
				const float a1 = ws->s1_buf[2 * ip], b1 = ws->s1_buf[2 * ip + 1];
				const float c1 = ws->s1_buf[2 * in], d1 = ws->s1_buf[2 * in + 1];
				s1 += (double)a1 * a1 + b1 * b1 + (double)c1 * c1 + d1 * d1;
				sx += (double)hypotf(a1 * a0 + b1 * b0, b1 * a0 - a1 * b0);
				sx += (double)hypotf(c1 * c0 + d1 * d0, d1 * c0 - c1 * d0);
			}
			cnt += 2;
		}
	}
	*n0_out = (cnt > 0) ? (float)fmax(s0 / (double)cnt, 1e-12) : 1e-12f;
	*n1_out = (ports >= 2 && cnt > 0) ? (float)fmax(s1 / (double)cnt, 1e-12) : 1e-12f;
	*nx_out = (ports >= 2 && cnt > 0) ? (float)fmax(sx / (double)cnt, 1e-12) : 1e-12f;
}

typedef struct {
	float k_dd_db;
	float nu_rms_hz;
	bool  dyn_det;
	float dyn_hz;
	float dyn_ns;
	float dyn_snr_db;
} dd_single_t;

static void score_single_port(noscatter_ws_t *ws, int n_frames, double frame_dt_s,
			      bool phase_only, float g0, float n0, dd_single_t *res)
{
	const float df_hz = (float)(1.0 / ((double)NOSCATTER_N_FRAMES * frame_dt_s));
	const float dbin_ns = (float)(1.0e9 / ((double)NOSCATTER_DD_NFFT * 90000.0));
	const int dc_guard = (2 * NOSCATTER_N_FRAMES + n_frames - 1) / n_frames;
	double p_coh = 0.0, p_diff = 0.0, nu_num = 0.0, nu_den = 0.0;
	float best_snr = -100.0f, best_hz = 0.0f, best_ns = 0.0f;
	for (int d = 0; d < 32; d++) {
		fft_doppler_bin(ws, 0, d, n_frames, phase_only, g0, ws->s0_buf);
		float s0 = 0.0f;
		for (int v = 0; v < NOSCATTER_N_FRAMES; v++) {
			const int sv = (v > NOSCATTER_N_FRAMES / 2) ? (v - NOSCATTER_N_FRAMES) : v;
			if (abs(sv) <= dc_guard) {
				s0 += ws->s0_buf[2 * v] * ws->s0_buf[2 * v] +
				      ws->s0_buf[2 * v + 1] * ws->s0_buf[2 * v + 1];
			}
		}
		const float thr = s0 * 0.001f;
		for (int v = 0; v < NOSCATTER_N_FRAMES; v++) {
			const int sv = (v > NOSCATTER_N_FRAMES / 2) ? (v - NOSCATTER_N_FRAMES) : v;
			const float e = ws->s0_buf[2 * v] * ws->s0_buf[2 * v] +
					ws->s0_buf[2 * v + 1] * ws->s0_buf[2 * v + 1];
			if (d < 24 && e > n0 * 8.0f && (abs(sv) <= dc_guard || e > thr)) {
				const double hz = (double)sv * df_hz;
				nu_num += (double)e * hz * hz;
				nu_den += (double)e;
			}
			if (abs(sv) > dc_guard && e > thr) {
				const float snr = 10.0f * log10f(fmaxf(e, 1e-12f) / n0);
				if (snr > best_snr) {
					best_snr = snr; best_hz = (float)sv * df_hz;
					best_ns = (float)(d - NOSCATTER_DD_PRE_BINS) * dbin_ns;
				}
			}
			if (d < 24 && s0 > n0 * 10.0f) {
				const float ex = fmaxf(e - n0, 0.0f);
				if (abs(sv) <= dc_guard) p_coh += (double)ex;
				else p_diff += (double)ex;
			}
		}
	}
	float kdd = 10.0f * log10f((float)(fmax(p_coh, 1e-12) / fmax(p_diff, 1e-12)));
	if (kdd > 40.0f) kdd = 40.0f;
	if (kdd < -10.0f) kdd = -10.0f;
	res->k_dd_db = kdd;
	res->nu_rms_hz = (nu_den > 0.0) ? (float)sqrt(nu_num / nu_den) : 0.0f;
	res->dyn_hz = best_hz; res->dyn_ns = best_ns;
	res->dyn_snr_db = best_snr; res->dyn_det = (best_snr >= 14.0f);
}

static void score_cross_port(noscatter_ws_t *ws, int n_frames, double frame_dt_s,
			     float n0, float n1, float nx, noscatter_dd_t *dd)
{
	const float df_hz = (float)(1.0 / ((double)NOSCATTER_N_FRAMES * frame_dt_s));
	const float dbin_ns = (float)(1.0e9 / ((double)NOSCATTER_DD_NFFT * 90000.0));
	const int dc_guard = (2 * NOSCATTER_N_FRAMES + n_frames - 1) / n_frames;
	float best_xsnr = -100.0f;
	for (int d = 0; d < 32; d++) {
		fft_doppler_bin(ws, 0, d, n_frames, false, 1.0f, ws->s0_buf);
		fft_doppler_bin(ws, 1, d, n_frames, false, 1.0f, ws->s1_buf);
		float s0_dc = 0.0f, s1_dc = 0.0f;
		for (int v = 0; v < NOSCATTER_N_FRAMES; v++) {
			const int sv = (v > NOSCATTER_N_FRAMES / 2) ? (v - NOSCATTER_N_FRAMES) : v;
			if (abs(sv) <= dc_guard) {
				s0_dc += ws->s0_buf[2 * v] * ws->s0_buf[2 * v] + ws->s0_buf[2 * v + 1] * ws->s0_buf[2 * v + 1];
				s1_dc += ws->s1_buf[2 * v] * ws->s1_buf[2 * v] + ws->s1_buf[2 * v + 1] * ws->s1_buf[2 * v + 1];
			}
		}
		for (int v = 0; v < NOSCATTER_N_FRAMES; v++) {
			const int sv = (v > NOSCATTER_N_FRAMES / 2) ? (v - NOSCATTER_N_FRAMES) : v;
			if (abs(sv) <= dc_guard) continue;
			const float a0 = ws->s0_buf[2 * v], b0 = ws->s0_buf[2 * v + 1];
			const float a1 = ws->s1_buf[2 * v], b1 = ws->s1_buf[2 * v + 1];
			const float e0 = a0 * a0 + b0 * b0, e1 = a1 * a1 + b1 * b1;
			if (e0 <= s0_dc * 0.001f || e1 <= s1_dc * 0.001f) continue;
			const float p0s = 10.0f * log10f(fmaxf(e0, 1e-12f) / n0);
			const float p1s = 10.0f * log10f(fmaxf(e1, 1e-12f) / n1);
			if (p0s < 14.0f || p1s < 12.0f) continue;
			const float xr = a1 * a0 + b1 * b0, xi = b1 * a0 - a1 * b0;
			const float xsnr = 10.0f * log10f(fmaxf(hypotf(xr, xi), 1e-12f) / nx);
			if (xsnr >= 14.0f && xsnr > best_xsnr) {
				best_xsnr = xsnr;
				dd->xport_det = true;
				dd->xport_hz = (float)sv * df_hz;
				dd->xport_ns = (float)(d - NOSCATTER_DD_PRE_BINS) * dbin_ns;
				dd->xport_snr_db = xsnr;
				dd->xport_p0_snr_db = p0s;
				dd->xport_p1_snr_db = p1s;
				dd->xport_amp_db = 10.0f * log10f(fmaxf(e1, 1e-12f) / fmaxf(e0, 1e-12f));
				dd->xport_phase_deg = atan2f(xi, xr) * NS_RAD2DEG;
			}
		}
	}
}

static float rho_at_lag(const noscatter_ws_t *ws, int n_frames, int lag)
{
	if (lag <= 0 || lag >= n_frames) return NAN;
	double sr = 0.0, si = 0.0, ea = 0.0, eb = 0.0;
	int pairs = 0;
	for (int k = 0; k + lag < n_frames; k++) {
		if (!ws->frame_ok[k] || !ws->frame_ok[k + lag]) continue;
		pairs++;
		for (int d = 0; d < 16; d++) {
			const double ar = ws->cir_ratio_re[0][d][k], ai = ws->cir_ratio_im[0][d][k];
			const double br = ws->cir_ratio_re[0][d][k + lag], bi = ws->cir_ratio_im[0][d][k + lag];
			sr += br * ar + bi * ai; si += bi * ar - br * ai;
			ea += ar * ar + ai * ai; eb += br * br + bi * bi;
		}
	}
	const double den = sqrt(ea * eb);
	return (pairs > 0 && den > 1e-12) ? (float)(hypot(sr, si) / den) : NAN;
}

static void compute_temporal_lags(const noscatter_ws_t *ws, int n_frames,
				  double frame_dt_s, noscatter_dd_t *dd)
{
	dd->rho_1s = rho_at_lag(ws, n_frames, 100);
	dd->rho_2s = rho_at_lag(ws, n_frames, 200);
	dd->rho_5s = rho_at_lag(ws, n_frames, 500);
	dd->rho_8s = rho_at_lag(ws, n_frames, 800);
	const int max_lag = (n_frames > 800) ? 800 : (n_frames - 1);
	float prev_rho = 1.0f, tc = NAN;
	int prev_lag = 0;
	bool got = false;
	for (int lag = 10; lag <= max_lag; lag += 10) {
		const float rho = rho_at_lag(ws, n_frames, lag);
		if (!isfinite(rho)) continue;
		if (!got && rho < 0.50f) {
			const float dp = (prev_rho > rho) ? (prev_rho - rho) : 1e-6f;
			tc = ((float)prev_lag + (float)(lag - prev_lag) * (prev_rho - 0.50f) / dp) * (float)frame_dt_s;
			got = true;
		}
		prev_rho = rho; prev_lag = lag;
	}
	if (!got && prev_lag > 0) tc = (float)prev_lag * (float)frame_dt_s;
	dd->tc_50_s = tc;
}

static void build_tracks(noscatter_band_res_t *out)
{
	int nt = 0;
	int s = 0;
	for (int it = 0; it < NOSCATTER_STFT_SLICES && s < out->n_slices && nt < NOSCATTER_MAX_TRACKS; it++) {
		if (out->slices[s].peak_snr_db < 13.0f) { s++; continue; }
		const int st = s;
		int end = s, gap = 0;
		for (int j = s + 1; j < out->n_slices; j++) {
			if (out->slices[j].peak_snr_db >= 13.0f) { end = j; gap = 0; }
			else if (gap < 1) gap++;
			else break;
		}
		s = end + 1;
		int cnt = 0;
		double st_t = 0.0, st_f = 0.0, st_tt = 0.0, st_tf = 0.0;
		float best_snr = -100.0f, best_d = 0.0f;
		for (int j = st; j <= end; j++) {
			if (out->slices[j].peak_snr_db < 13.0f) continue;
			const double t = out->slices[j].t_s, f = out->slices[j].peak_hz;
			st_t += t; st_f += f; st_tt += t * t; st_tf += t * f;
			if (out->slices[j].peak_snr_db > best_snr) {
				best_snr = out->slices[j].peak_snr_db;
				best_d = out->slices[j].best_d_ns;
			}
			cnt++;
		}
		if (cnt < 3) continue;
		const double mt = st_t / (double)cnt, mf = st_f / (double)cnt;
		const double denom = st_tt - (double)cnt * mt * mt;
		noscatter_track_t *tk = &out->tracks[nt++];
		tk->t_start_s = out->slices[st].t_s;
		tk->t_end_s = out->slices[end].t_s;
		tk->dur_s = tk->t_end_s - tk->t_start_s;
		tk->nu_mean_hz = (float)mf;
		tk->nu_slope_hz_s = (denom > 1e-6) ? (float)((st_tf - (double)cnt * mt * mf) / denom) : 0.0f;
		tk->peak_snr_db = best_snr;
		tk->delay_ns = best_d;
	}
	out->n_tracks = nt;
}

static void stft_slice_score(noscatter_ws_t *ws, int off, const float *mu_re,
			     const float *mu_im, float df_stft, float dbin_ns,
			     float t_s, noscatter_slice_t *sl)
{
	double nsum = 0.0;
	int ncnt = 0;
	for (int d = NOSCATTER_DD_NOISE_LO; d < NOSCATTER_DD_BINS; d++) {
		for (int i = 0; i < NOSCATTER_STFT_WIN; i++) {
			const float w = 0.5f * (1.0f - cosf((float)(NS_TWO_PI * (double)i / (double)NOSCATTER_STFT_WIN)));
			ws->stft_buf[2 * i] = w * (ws->cir_ratio_re[0][d][off + i] - mu_re[d]);
			ws->stft_buf[2 * i + 1] = w * (ws->cir_ratio_im[0][d][off + i] - mu_im[d]);
		}
		novsa_fft_radix2(ws->stft_buf, NOSCATTER_STFT_WIN, -1);
		for (int v = 16; v <= 48; v++) {
			const int in = NOSCATTER_STFT_WIN - v;
			nsum += ws->stft_buf[2 * v] * ws->stft_buf[2 * v] + ws->stft_buf[2 * v + 1] * ws->stft_buf[2 * v + 1];
			nsum += ws->stft_buf[2 * in] * ws->stft_buf[2 * in] + ws->stft_buf[2 * in + 1] * ws->stft_buf[2 * in + 1];
			ncnt += 2;
		}
	}
	const float nf = (ncnt > 0) ? (float)fmax(nsum / (double)ncnt, 1e-12) : 1e-12f;
	float best_snr = -100.0f, best_hz = 0.0f, best_d = 0.0f;
	for (int d = 4; d < 24; d++) {
		for (int i = 0; i < NOSCATTER_STFT_WIN; i++) {
			const float w = 0.5f * (1.0f - cosf((float)(NS_TWO_PI * (double)i / (double)NOSCATTER_STFT_WIN)));
			ws->stft_buf[2 * i] = w * (ws->cir_ratio_re[0][d][off + i] - mu_re[d]);
			ws->stft_buf[2 * i + 1] = w * (ws->cir_ratio_im[0][d][off + i] - mu_im[d]);
		}
		novsa_fft_radix2(ws->stft_buf, NOSCATTER_STFT_WIN, -1);
		for (int v = 0; v < NOSCATTER_STFT_WIN; v++) {
			const int sv = (v > NOSCATTER_STFT_WIN / 2) ? (v - NOSCATTER_STFT_WIN) : v;
			if (abs(sv) <= 2) continue;
			const float e = ws->stft_buf[2 * v] * ws->stft_buf[2 * v] + ws->stft_buf[2 * v + 1] * ws->stft_buf[2 * v + 1];
			const float snr = 10.0f * log10f(fmaxf(e, 1e-12f) / nf);
			if (snr > best_snr) {
				best_snr = snr; best_hz = (float)sv * df_stft;
				best_d = (float)(d - NOSCATTER_DD_PRE_BINS) * dbin_ns;
			}
		}
	}
	sl->t_s = t_s; sl->peak_hz = best_hz; sl->peak_snr_db = best_snr; sl->best_d_ns = best_d;
}

static void run_stft(noscatter_ws_t *ws, int n_frames, double frame_dt_s,
		     noscatter_band_res_t *out)
{
	if (n_frames < NOSCATTER_STFT_WIN) { out->n_slices = 0; out->n_tracks = 0; return; }
	const int n_sl = 1 + (n_frames - NOSCATTER_STFT_WIN) / NOSCATTER_STFT_HOP;
	const int max_sl = (n_sl > NOSCATTER_STFT_SLICES) ? NOSCATTER_STFT_SLICES : n_sl;
	const float df_stft = (float)(1.0 / ((double)NOSCATTER_STFT_WIN * frame_dt_s));
	const float dbin_ns = (float)(1.0e9 / ((double)NOSCATTER_DD_NFFT * 90000.0));
	float mu_re[NOSCATTER_DD_BINS] = { 0.0f }, mu_im[NOSCATTER_DD_BINS] = { 0.0f };
	for (int d = 0; d < NOSCATTER_DD_BINS; d++) {
		double sr = 0.0, si = 0.0;
		for (int k = 0; k < n_frames; k++) {
			sr += ws->cir_ratio_re[0][d][k]; si += ws->cir_ratio_im[0][d][k];
		}
		mu_re[d] = (float)(sr / (double)n_frames); mu_im[d] = (float)(si / (double)n_frames);
	}
	for (int s = 0; s < max_sl; s++) {
		const int off = s * NOSCATTER_STFT_HOP;
		const float t_s = ((float)off + 0.5f * (float)NOSCATTER_STFT_WIN) * (float)frame_dt_s;
		stft_slice_score(ws, off, mu_re, mu_im, df_stft, dbin_ns, t_s, &out->slices[s]);
	}
	out->n_slices = max_sl;
	build_tracks(out);
}

void noscatter_run_dd(noscatter_ws_t *ws, const novsa_cell_t *cell,
		      int n_frames, double frame_dt_s, noscatter_band_res_t *out)
{
	const int ports = (cell->ports >= 2) ? 2 : 1;
	const int pk256 = find_pk256(ws, cell->nprb, n_frames);
	for (int p = 0; p < ports; p++) {
		fill_port_ratio(ws, cell, p, n_frames, pk256);
		interp_port_gaps(ws, p, n_frames);
	}
	const float g0 = port_los_median(ws, 0, n_frames);
	const float g1 = (ports >= 2) ? port_los_median(ws, 1, n_frames) : 1.0f;
	float n0 = 1e-12f, n1 = 1e-12f, nx = 1e-12f;
	float n0p = 1e-12f, n1p = 1e-12f, nxp = 1e-12f;
	estimate_dd_noise(ws, ports, n_frames, false, g0, g1, &n0, &n1, &nx);
	dd_single_t dr = { 0 }, dp = { 0 };
	score_single_port(ws, n_frames, frame_dt_s, false, g0, n0, &dr);
	estimate_dd_noise(ws, 1, n_frames, true, g0, g1, &n0p, &n1p, &nxp);
	score_single_port(ws, n_frames, frame_dt_s, true, g0, n0p, &dp);
	noscatter_dd_t *dd = &out->dd;
	memset(dd, 0, sizeof(*dd));
	dd->k_dd_ratio_db = dr.k_dd_db; dd->nu_rms_ratio_hz = dr.nu_rms_hz;
	dd->dyn_ratio_det = dr.dyn_det; dd->dyn_ratio_hz = dr.dyn_hz;
	dd->dyn_ratio_ns = dr.dyn_ns; dd->dyn_ratio_snr_db = dr.dyn_snr_db;
	dd->k_dd_phase_db = dp.k_dd_db; dd->nu_rms_phase_hz = dp.nu_rms_hz;
	dd->dyn_phase_det = dp.dyn_det; dd->dyn_phase_hz = dp.dyn_hz;
	dd->dyn_phase_ns = dp.dyn_ns; dd->dyn_phase_snr_db = dp.dyn_snr_db;
	dd->xport_hz = NAN; dd->xport_ns = NAN; dd->xport_snr_db = NAN;
	dd->xport_p0_snr_db = NAN; dd->xport_p1_snr_db = NAN;
	dd->xport_amp_db = NAN; dd->xport_phase_deg = NAN;
	if (ports >= 2) score_cross_port(ws, n_frames, frame_dt_s, n0, n1, nx, dd);
	compute_temporal_lags(ws, n_frames, frame_dt_s, dd);
	run_stft(ws, n_frames, frame_dt_s, out);
}
