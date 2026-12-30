/* SPDX-License-Identifier: AGPL-3.0-or-later */
/* NoScatter v1.0.0: Online 100 Hz streaming CRS ingestion & sub-picosecond
 * two-pass cross-spectral template alignment. Zero heap, 0 B .data/.bss. */
#include "noscatter.h"

#include <math.h>
#include <string.h>

#define NS_TWO_PI  6.28318530717958647692
#define NS_PI      3.14159265358979323846
#define NS_SQRT1_2 0.70710678118654752440f

static double sym_start_30m(int l)
{
	if (l == 1) return 2352.0;
	if (l == 7) return 15520.0;
	return 160.0;
}

static int crs_fft_bin(int k_log, int nprb)
{
	const int half = 6 * nprb;
	return (k_log < half) ? (NOVSA_NFFT - half + k_log) : (1 + k_log - half);
}

double noscatter_crs_sc_hz(int k_log, int nprb)
{
	const int half = 6 * nprb;
	const int sc = (k_log < half) ? (k_log - half) : (1 + k_log - half);
	return (double)sc * 15000.0;
}

int noscatter_crs_shift(int l, int port, int pci)
{
	const int ns = l / 7;
	const int ls = l % 7;
	int v = 0;
	if (port == 0) v = (ls == 0) ? 0 : 3;
	else if (port == 1) v = (ls == 0) ? 3 : 0;
	else if (port == 2) v = (ns & 1) ? 3 : 0;
	else v = (ns & 1) ? 0 : 3;
	return (v + (pci % 6)) % 6;
}

static void crs_gen_sf0(int l, int port, int pci, int nprb,
			float rr[NOSCATTER_MAX_CRS], float ri[NOSCATTER_MAX_CRS],
			int *shift_out)
{
	const int ns = l / 7;
	const int ls = l % 7;
	const uint32_t c_init = 1024U * (uint32_t)(7 * (ns + 1) + ls + 1) *
				(uint32_t)(2 * pci + 1) + (uint32_t)(2 * pci + 1);
	uint32_t x1 = 0U, x2 = 0U;
	novsa_gold_init(c_init, &x1, &x2);
	const int skip = 2 * (110 - nprb);
	for (int i = 0; i < skip; i++) (void)novsa_gold_bit(&x1, &x2);
	for (int m = 0; m < 2 * nprb; m++) {
		rr[m] = novsa_gold_bit(&x1, &x2) ? -NS_SQRT1_2 : NS_SQRT1_2;
		ri[m] = novsa_gold_bit(&x1, &x2) ? -NS_SQRT1_2 : NS_SQRT1_2;
	}
	*shift_out = noscatter_crs_shift(l, port, pci);
}

static float cp_corr_sym0(const int16_t *iq40, int n_samp, int base)
{
	const int lag = 2667;
	const int p = base + 208;
	if (p - 208 < 0 || p - 1 + lag >= n_samp) return 0.0f;
	float sr = 0.0f, si = 0.0f, ex = 0.0f, ey = 0.0f;
	for (int i = 1; i <= 208; i++) {
		const int a = p - i, b = a + lag;
		const float ar = (float)iq40[2 * a], ai = (float)iq40[2 * a + 1];
		const float br = (float)iq40[2 * b], bi = (float)iq40[2 * b + 1];
		sr += ar * br + ai * bi;
		si += ai * br - ar * bi;
		ex += ar * ar + ai * ai;
		ey += br * br + bi * bi;
	}
	return sqrtf(sr * sr + si * si) / (sqrtf(ex * ey) + 1e-6f);
}

static double coarse_sym0(const int16_t *iq40, int n_samp, double lead_40m,
			  int span, int step)
{
	double best_pos = lead_40m;
	float best_m = -1.0f;
	const int lo = (int)floor(lead_40m) - span;
	const int hi = (int)ceil(lead_40m) + span;
	for (int p = lo; p <= hi; p += step) {
		if (p < 4 || p + 2900 >= n_samp) continue;
		const float m = cp_corr_sym0(iq40, n_samp, p);
		if (m > best_m) { best_m = m; best_pos = (double)p; }
	}
	const int rlo = (int)llround(best_pos) - step;
	const int rhi = (int)llround(best_pos) + step;
	for (int p = rlo; p <= rhi; p += 4) {
		if (p < 4 || p + 2900 >= n_samp) continue;
		const float m = cp_corr_sym0(iq40, n_samp, p);
		if (m > best_m) { best_m = m; best_pos = (double)p; }
	}
	return best_pos;
}

static void extract_port_from_fft(const float *fft_buf, int l, int port,
				  const novsa_cell_t *cell, float *hr, float *hi)
{
	float rr[NOSCATTER_MAX_CRS], ri[NOSCATTER_MAX_CRS];
	int shift = 0;
	crs_gen_sf0(l, port, cell->pci, cell->nprb, rr, ri, &shift);
	const int n_crs = 2 * cell->nprb;
	for (int m = 0; m < n_crs; m++) {
		const int b = crs_fft_bin(6 * m + shift, cell->nprb);
		const float yr = fft_buf[2 * b], yi = fft_buf[2 * b + 1];
		hr[m] = yr * rr[m] + yi * ri[m];
		hi[m] = yi * rr[m] - yr * ri[m];
	}
}

static void resample_fft_sym(novsa_ws_t *lw, const int16_t *iq40, int n_samp,
			     double sym0_40m, int l, float cfo_hz)
{
	const double step = NOVSA_FS_40M / NOVSA_FS_30M;
	novsa_resample_sym_40m(iq40, n_samp, sym0_40m + sym_start_30m(l) * step,
			       cfo_hz, lw, lw->fft_buf);
	novsa_fft_radix2(lw->fft_buf, NOVSA_NFFT, -1);
}

static float cir_peak_dt_s(novsa_ws_t *lw, const float *hr, const float *hi,
			   int nprb, int nfft)
{
	const int n_crs = 2 * nprb;
	memset(lw->scratch, 0, (size_t)(2 * nfft) * sizeof(float));
	for (int m = 0; m < n_crs; m++) {
		const float w = 0.5f * (1.0f - cosf((float)(NS_TWO_PI * (double)m / (double)(n_crs - 1))));
		const int db = (m < nprb) ? (nfft - nprb + m) : (m - nprb);
		lw->scratch[2 * db] = w * hr[m];
		lw->scratch[2 * db + 1] = w * hi[m];
	}
	novsa_fft_radix2(lw->scratch, nfft, 1);
	int pk = 0;
	float pk_e = -1.0f;
	for (int i = 0; i < nfft; i++) {
		const float re = lw->scratch[2 * i], im = lw->scratch[2 * i + 1];
		const float e = re * re + im * im;
		if (e > pk_e) { pk_e = e; pk = i; }
	}
	const int mask = nfft - 1;
	const int i0 = (pk + mask) & mask, i2 = (pk + 1) & mask;
	const float e0 = lw->scratch[2 * i0] * lw->scratch[2 * i0] + lw->scratch[2 * i0 + 1] * lw->scratch[2 * i0 + 1];
	const float e2 = lw->scratch[2 * i2] * lw->scratch[2 * i2] + lw->scratch[2 * i2 + 1] * lw->scratch[2 * i2 + 1];
	const float den = e0 - 2.0f * pk_e + e2;
	float sub = (fabsf(den) > 1e-12f) ? (0.5f * (e0 - e2) / den) : 0.0f;
	if (sub < -0.6f) sub = -0.6f;
	if (sub > 0.6f) sub = 0.6f;
	const float spk = ((pk > nfft / 2) ? (float)(pk - nfft) : (float)pk) + sub;
	return spk / ((float)nfft * 90000.0f);
}

static float crs_sinr_db(const float *hr, const float *hi, int n_crs)
{
	double psum = 0.0, d2 = 0.0;
	for (int m = 0; m < n_crs; m++) {
		psum += (double)hr[m] * hr[m] + (double)hi[m] * hi[m];
	}
	for (int m = 1; m + 1 < n_crs; m++) {
		const double dr = (double)hr[m + 1] - 2.0 * hr[m] + hr[m - 1];
		const double di = (double)hi[m + 1] - 2.0 * hi[m] + hi[m - 1];
		d2 += dr * dr + di * di;
	}
	const double pwr = psum / (double)n_crs;
	const double sig2 = fmax(d2 / (double)(6 * (n_crs - 2)), 1e-12);
	return (float)(10.0 * log10(fmax(pwr, 1e-12) / sig2));
}

static void apply_delay_shift(float *hr, float *hi, int nprb, int pci,
			      int l, int port, double dt_s)
{
	const int shift = noscatter_crs_shift(l, port, pci);
	const double dphi = -NS_TWO_PI * 90000.0 * dt_s;
	const float dc = cosf((float)dphi), ds = sinf((float)dphi);
	for (int h = 0; h < 2; h++) {
		const int base = h * nprb;
		const double f0 = noscatter_crs_sc_hz(6 * base + shift, nprb);
		const float a0 = (float)(-NS_TWO_PI * f0 * dt_s);
		float wr = cosf(a0), wi = sinf(a0);
		for (int i = 0; i < nprb; i++) {
			const int m = base + i;
			const float r = hr[m], im = hi[m];
			hr[m] = r * wr - im * wi;
			hi[m] = r * wi + im * wr;
			const float nr = wr * dc - wi * ds;
			wi = wr * ds + wi * dc;
			wr = nr;
		}
	}
}

static float xspec_peak_dt_s(novsa_ws_t *lw, const float *hr, const float *hi,
			     const float *rr, const float *ri, int nprb,
			     float *pr_out, float *pi_out)
{
	const int n_crs = 2 * nprb;
	const int nfft = NOSCATTER_CIR_NFFT;
	memset(lw->scratch, 0, (size_t)(2 * nfft) * sizeof(float));
	for (int m = 0; m < n_crs; m++) {
		const float w = 0.5f * (1.0f - cosf((float)(NS_TWO_PI * (double)m / (double)(n_crs - 1))));
		const int db = (m < nprb) ? (nfft - nprb + m) : (m - nprb);
		lw->scratch[2 * db] = w * (hr[m] * rr[m] + hi[m] * ri[m]);
		lw->scratch[2 * db + 1] = w * (hi[m] * rr[m] - hr[m] * ri[m]);
	}
	novsa_fft_radix2(lw->scratch, nfft, 1);
	int pk = 0;
	float pk_e = -1.0f;
	for (int i = 0; i < nfft; i++) {
		const float re = lw->scratch[2 * i], im = lw->scratch[2 * i + 1];
		const float e = re * re + im * im;
		if (e > pk_e) { pk_e = e; pk = i; }
	}
	const int mask = nfft - 1;
	const int i0 = (pk + mask) & mask, i2 = (pk + 1) & mask;
	const float e0 = lw->scratch[2 * i0] * lw->scratch[2 * i0] + lw->scratch[2 * i0 + 1] * lw->scratch[2 * i0 + 1];
	const float e2 = lw->scratch[2 * i2] * lw->scratch[2 * i2] + lw->scratch[2 * i2 + 1] * lw->scratch[2 * i2 + 1];
	const float den = e0 - 2.0f * pk_e + e2;
	float sub = (fabsf(den) > 1e-12f) ? (0.5f * (e0 - e2) / den) : 0.0f;
	if (sub < -0.6f) sub = -0.6f;
	if (sub > 0.6f) sub = 0.6f;
	if (pr_out && pi_out) {
		const float mag = (pk_e > 0.0f) ? sqrtf(pk_e) : 0.0f;
		const float inv = (mag > 1e-12f) ? (1.0f / mag) : 0.0f;
		*pr_out = (mag > 1e-12f) ? (lw->scratch[2 * pk] * inv) : 1.0f;
		*pi_out = (mag > 1e-12f) ? (lw->scratch[2 * pk + 1] * inv) : 0.0f;
	}
	const float spk = ((pk > nfft / 2) ? (float)(pk - nfft) : (float)pk) + sub;
	return spk / ((float)nfft * 90000.0f);
}

void noscatter_ws_init(noscatter_ws_t *ws)
{
	if (!ws) return;
	memset(ws, 0, sizeof(*ws));
	novsa_ws_init(&ws->lte_ws);
	ws->ready = true;
}

void noscatter_band_reset(noscatter_ws_t *ws)
{
	if (!ws) return;
	memset(ws->frame_ok, 0, sizeof(ws->frame_ok));
	memset(ws->frame_sinr_db, 0, sizeof(ws->frame_sinr_db));
	memset(ws->frame_sym0_ns, 0, sizeof(ws->frame_sym0_ns));
	memset(ws->post_align_dt_ns, 0, sizeof(ws->post_align_dt_ns));
	memset(ws->los_mag, 0, sizeof(ws->los_mag));
	memset(ws->los_med, 0, sizeof(ws->los_med));
	memset(ws->pdp_avg, 0, sizeof(ws->pdp_avg));
	memset(ws->h_avg_re, 0, sizeof(ws->h_avg_re));
	memset(ws->h_avg_im, 0, sizeof(ws->h_avg_im));
	memset(ws->raw_c0_re, 0, sizeof(ws->raw_c0_re));
	memset(ws->raw_c0_im, 0, sizeof(ws->raw_c0_im));
}

int noscatter_prelock_40m(noscatter_ws_t *ws, const int16_t *iq40, int n_samp,
			  const novsa_cell_t *cell, double lead_40m,
			  double *sym0_out, float *cfo_out, float *sinr_out)
{
	if (!ws || !iq40 || !cell || !novsa_valid_nprb(cell->nprb) || n_samp < 42000) return -1;
	if (!ws->ready) noscatter_ws_init(ws);
	novsa_ws_t *lw = &ws->lte_ws;
	const double c = coarse_sym0(iq40, n_samp, lead_40m, 800, 40);
	resample_fft_sym(lw, iq40, n_samp, c, 0, cell->cfo_hz);
	extract_port_from_fft(lw->fft_buf, 0, 0, cell, lw->crs_p01_re[0][0], lw->crs_p01_im[0][0]);
	const double sym0_p1 = c + (double)cir_peak_dt_s(lw, lw->crs_p01_re[0][0],
							 lw->crs_p01_im[0][0], cell->nprb, 256) * NOVSA_FS_40M;
	float cfo = cell->cfo_hz;
	const int n_crs = 2 * cell->nprb;
	for (int it = 0; it < 2; it++) {
		resample_fft_sym(lw, iq40, n_samp, sym0_p1, 0, cfo);
		extract_port_from_fft(lw->fft_buf, 0, 0, cell, lw->crs_p01_re[0][0], lw->crs_p01_im[0][0]);
		resample_fft_sym(lw, iq40, n_samp, sym0_p1, 7, cfo);
		extract_port_from_fft(lw->fft_buf, 7, 0, cell, lw->crs_p01_re[0][1], lw->crs_p01_im[0][1]);
		double cr = 0.0, ci = 0.0, ea = 0.0, eb = 0.0;
		for (int m = 0; m < n_crs; m++) {
			const double ar = lw->crs_p01_re[0][0][m], ai = lw->crs_p01_im[0][0][m];
			const double br = lw->crs_p01_re[0][1][m], bi = lw->crs_p01_im[0][1][m];
			cr += br * ar + bi * ai; ci += bi * ar - br * ai;
			ea += ar * ar + ai * ai; eb += br * br + bi * bi;
		}
		if (sqrt(ea * eb) <= 1e-12 || sqrt(cr * cr + ci * ci) / sqrt(ea * eb) < 0.40) return -2;
		const float df = (float)(atan2(ci, cr) / (NS_TWO_PI * 0.0005));
		if (fabsf(df) < 900.0f) cfo += df;
	}
	const float dt = cir_peak_dt_s(lw, lw->crs_p01_re[0][0], lw->crs_p01_im[0][0],
				       cell->nprb, NOSCATTER_CIR_NFFT);
	const float sinr = crs_sinr_db(lw->crs_p01_re[0][0], lw->crs_p01_im[0][0], n_crs);
	if (sym0_out) *sym0_out = sym0_p1 + (double)dt * NOVSA_FS_40M;
	if (cfo_out) *cfo_out = cfo;
	if (sinr_out) *sinr_out = sinr;
	return (sinr >= 10.0f) ? 0 : -2;
}

int noscatter_ingest_stream_frame(noscatter_ws_t *ws, int frame_idx,
				  const int16_t *iq40, int n_samp,
				  const novsa_cell_t *cell, double lead_40m,
				  float cfo_hz, double *dt_nudge_40m)
{
	if (!ws || !iq40 || !cell || frame_idx < 0 || frame_idx >= NOSCATTER_N_FRAMES) return -1;
	if (!novsa_valid_nprb(cell->nprb) || cell->ports < 1 || n_samp < 3100) return -1;
	if (lead_40m < 32.0 || lead_40m + 2960.0 > (double)n_samp) return -2;
	if (!ws->ready) noscatter_ws_init(ws);
	const int ports = (cell->ports >= 2) ? 2 : 1;
	const double sym0_safe = lead_40m - 32.0;
	resample_fft_sym(&ws->lte_ws, iq40, n_samp, sym0_safe, 0, cfo_hz);
	extract_port_from_fft(ws->lte_ws.fft_buf, 0, 0, cell,
			      ws->h_re[0][frame_idx], ws->h_im[0][frame_idx]);
	if (ports >= 2) {
		extract_port_from_fft(ws->lte_ws.fft_buf, 0, 1, cell,
				      ws->h_re[1][frame_idx], ws->h_im[1][frame_idx]);
	}
	const float sinr = crs_sinr_db(ws->h_re[0][frame_idx], ws->h_im[0][frame_idx], 2 * cell->nprb);
	if (!isfinite(sinr) || sinr < 8.0f) return -2;
	const float dt0_s = cir_peak_dt_s(&ws->lte_ws, ws->h_re[0][frame_idx],
					  ws->h_im[0][frame_idx], cell->nprb, 256);
	if (!isfinite(dt0_s) || fabsf(dt0_s) > 4.0e-6f) return -2;
	for (int p = 0; p < ports; p++) {
		apply_delay_shift(ws->h_re[p][frame_idx], ws->h_im[p][frame_idx],
				  cell->nprb, cell->pci, 0, p, -(double)dt0_s);
	}
	const double rel_dt_s = (double)dt0_s - (32.0 / NOVSA_FS_40M);
	ws->frame_sym0_ns[frame_idx] = (float)(rel_dt_s * 1.0e9);
	ws->frame_sinr_db[frame_idx] = sinr;
	ws->frame_ok[frame_idx] = 1U;
	if (dt_nudge_40m) *dt_nudge_40m = rel_dt_s * NOVSA_FS_40M;
	return 0;
}

static void sort_floats(float *a, int n)
{
	for (int i = 1; i < n; i++) {
		const float key = a[i];
		int j = i - 1;
		for (; j >= 0 && a[j] > key; j--) a[j + 1] = a[j];
		a[j + 1] = key;
	}
}

static float compute_median(float *tmp, int n)
{
	if (n <= 0) return 0.0f;
	sort_floats(tmp, n);
	return (n & 1) ? tmp[n / 2] : 0.5f * (tmp[n / 2 - 1] + tmp[n / 2]);
}

static void align_pass1(noscatter_ws_t *ws, const novsa_cell_t *cell,
			int n_frames, int ports, int k0)
{
	const int n_crs = 2 * cell->nprb;
	memcpy(ws->tmp_h0_re, ws->h_re[0][k0], (size_t)n_crs * sizeof(float));
	memcpy(ws->tmp_h0_im, ws->h_im[0][k0], (size_t)n_crs * sizeof(float));
	memset(ws->ref_h0_re, 0, (size_t)n_crs * sizeof(float));
	memset(ws->ref_h0_im, 0, (size_t)n_crs * sizeof(float));
	int nv = 0;
	for (int k = 0; k < n_frames; k++) {
		if (!ws->frame_ok[k]) continue;
		const float dt1 = xspec_peak_dt_s(&ws->lte_ws, ws->h_re[0][k], ws->h_im[0][k],
						  ws->tmp_h0_re, ws->tmp_h0_im, cell->nprb, NULL, NULL);
		for (int p = 0; p < ports; p++) {
			apply_delay_shift(ws->h_re[p][k], ws->h_im[p][k],
					  cell->nprb, cell->pci, 0, p, -(double)dt1);
		}
		float pr = 1.0f, pi = 0.0f;
		(void)xspec_peak_dt_s(&ws->lte_ws, ws->h_re[0][k], ws->h_im[0][k],
				      ws->tmp_h0_re, ws->tmp_h0_im, cell->nprb, &pr, &pi);
		for (int m = 0; m < n_crs; m++) {
			const float hr = ws->h_re[0][k][m], hi = ws->h_im[0][k][m];
			ws->ref_h0_re[m] += hr * pr + hi * pi;
			ws->ref_h0_im[m] += hi * pr - hr * pi;
		}
		nv++;
	}
	if (nv > 0) {
		const float inv = 1.0f / (float)nv;
		for (int m = 0; m < n_crs; m++) {
			ws->ref_h0_re[m] *= inv;
			ws->ref_h0_im[m] *= inv;
		}
	}
}

static void align_pass2_and_stats(noscatter_ws_t *ws, const novsa_cell_t *cell,
				  int n_frames, int ports, int *nv_out,
				  float *align_rms_out, float *sym0_rms_out)
{
	int nv = 0;
	double al_s2 = 0.0, s0_s = 0.0, s0_s2 = 0.0;
	for (int k = 0; k < n_frames; k++) {
		if (!ws->frame_ok[k]) continue;
		const float dt2 = xspec_peak_dt_s(&ws->lte_ws, ws->h_re[0][k], ws->h_im[0][k],
						  ws->ref_h0_re, ws->ref_h0_im, cell->nprb, NULL, NULL);
		for (int p = 0; p < ports; p++) {
			apply_delay_shift(ws->h_re[p][k], ws->h_im[p][k],
					  cell->nprb, cell->pci, 0, p, -(double)dt2);
		}
		const float post = xspec_peak_dt_s(&ws->lte_ws, ws->h_re[0][k], ws->h_im[0][k],
						   ws->ref_h0_re, ws->ref_h0_im, cell->nprb, NULL, NULL) * 1.0e9f;
		ws->post_align_dt_ns[k] = post;
		al_s2 += (double)post * post;
		s0_s += (double)ws->frame_sym0_ns[k];
		s0_s2 += (double)ws->frame_sym0_ns[k] * ws->frame_sym0_ns[k];
		nv++;
	}
	*nv_out = nv;
	*align_rms_out = (nv > 0) ? (float)sqrt(al_s2 / (double)nv) : NAN;
	if (nv > 1) {
		const double mu = s0_s / (double)nv;
		*sym0_rms_out = (float)sqrt(fmax(s0_s2 / (double)nv - mu * mu, 0.0));
	} else {
		*sym0_rms_out = NAN;
	}
}

static double compute_pdp_los_dt(noscatter_ws_t *ws, const novsa_cell_t *cell, int n_frames)
{
	const int n_crs = 2 * cell->nprb;
	const int nfft = NOSCATTER_CIR_NFFT;
	memset(ws->pdp_avg, 0, sizeof(ws->pdp_avg));
	for (int k = 0; k < n_frames; k++) {
		if (!ws->frame_ok[k]) continue;
		memset(ws->lte_ws.scratch, 0, (size_t)(2 * nfft) * sizeof(float));
		for (int m = 0; m < n_crs; m++) {
			const float w = 0.5f * (1.0f - cosf((float)(NS_TWO_PI * (double)m / (double)(n_crs - 1))));
			const int db = (m < cell->nprb) ? (nfft - cell->nprb + m) : (m - cell->nprb);
			ws->lte_ws.scratch[2 * db] = w * ws->h_re[0][k][m];
			ws->lte_ws.scratch[2 * db + 1] = w * ws->h_im[0][k][m];
		}
		novsa_fft_radix2(ws->lte_ws.scratch, nfft, 1);
		for (int i = 0; i < nfft; i++) {
			const float re = ws->lte_ws.scratch[2 * i], im = ws->lte_ws.scratch[2 * i + 1];
			ws->pdp_avg[i] += re * re + im * im;
		}
	}
	int pk = 0;
	float pke = -1.0f;
	for (int i = 0; i < nfft; i++) {
		if (ws->pdp_avg[i] > pke) { pke = ws->pdp_avg[i]; pk = i; }
	}
	return (double)((pk > nfft / 2) ? (pk - nfft) : pk) / ((double)nfft * 90000.0);
}

static void compute_los_medians(noscatter_ws_t *ws, const novsa_cell_t *cell,
				int n_frames, int ports, double dt_s)
{
	const int n_crs = 2 * cell->nprb;
	const float dphi = (float)(NS_TWO_PI * 90000.0 * dt_s);
	const float dc = cosf(dphi), ds = sinf(dphi);
	for (int p = 0; p < ports; p++) {
		int n_med = 0;
		const int sh = noscatter_crs_shift(0, p, cell->pci);
		const float aL = (float)(NS_TWO_PI * noscatter_crs_sc_hz(sh, cell->nprb) * dt_s);
		const float aU = (float)(NS_TWO_PI * noscatter_crs_sc_hz(6 * cell->nprb + sh, cell->nprb) * dt_s);
		const float w0r[2] = { cosf(aL), cosf(aU) }, w0i[2] = { sinf(aL), sinf(aU) };
		for (int k = 0; k < n_frames; k++) {
			if (!ws->frame_ok[k]) continue;
			float sr = 0.0f, si = 0.0f;
			for (int h = 0; h < 2; h++) {
				float wr = w0r[h], wi = w0i[h];
				const int base = h * cell->nprb;
				for (int i = 0; i < cell->nprb; i++) {
					const int m = base + i;
					sr += ws->h_re[p][k][m] * wr - ws->h_im[p][k][m] * wi;
					si += ws->h_re[p][k][m] * wi + ws->h_im[p][k][m] * wr;
					const float nr = wr * dc - wi * ds;
					wi = wr * ds + wi * dc; wr = nr;
				}
			}
			ws->raw_c0_re[p][k] = sr / (float)n_crs;
			ws->raw_c0_im[p][k] = si / (float)n_crs;
			ws->los_mag[p][k] = hypotf(ws->raw_c0_re[p][k], ws->raw_c0_im[p][k]);
			ws->sort_tmp[n_med++] = ws->los_mag[p][k];
		}
		ws->los_med[p] = compute_median(ws->sort_tmp, n_med);
	}
}

static void finish_avg_pdp(noscatter_ws_t *ws, const novsa_cell_t *cell, int nv)
{
	const int n_crs = 2 * cell->nprb;
	const int nfft = NOSCATTER_CIR_NFFT;
	memset(ws->pdp_avg, 0, sizeof(ws->pdp_avg));
	if (nv <= 0) return;
	const float inv = 1.0f / (float)nv;
	for (int m = 0; m < n_crs; m++) {
		ws->h_avg_re[m] *= inv;
		ws->h_avg_im[m] *= inv;
	}
	memset(ws->lte_ws.scratch, 0, (size_t)(2 * nfft) * sizeof(float));
	for (int m = 0; m < n_crs; m++) {
		const float w = 0.5f * (1.0f - cosf((float)(NS_TWO_PI * (double)m / (double)(n_crs - 1))));
		const int db = (m < cell->nprb) ? (nfft - cell->nprb + m) : (m - cell->nprb);
		ws->lte_ws.scratch[2 * db] = w * ws->h_avg_re[m];
		ws->lte_ws.scratch[2 * db + 1] = w * ws->h_avg_im[m];
	}
	novsa_fft_radix2(ws->lte_ws.scratch, nfft, 1);
	for (int i = 0; i < nfft; i++) {
		const float re = ws->lte_ws.scratch[2 * i], im = ws->lte_ws.scratch[2 * i + 1];
		ws->pdp_avg[i] = re * re + im * im;
	}
}

static void build_los_and_avg(noscatter_ws_t *ws, const novsa_cell_t *cell,
			      int n_frames, int ports, noscatter_band_res_t *out)
{
	const int n_crs = 2 * cell->nprb;
	const double dt_s = compute_pdp_los_dt(ws, cell, n_frames);
	compute_los_medians(ws, cell, n_frames, ports, dt_s);
	memset(ws->h_avg_re, 0, sizeof(ws->h_avg_re));
	memset(ws->h_avg_im, 0, sizeof(ws->h_avg_im));
	double ph_s2 = 0.0, g_s = 0.0, g_s2 = 0.0, sinr_s = 0.0;
	int nv = 0, n_ph = 0;
	float prev_ph = 0.0f;
	bool has_prev = false;
	for (int k = 0; k < n_frames; k++) {
		if (!ws->frame_ok[k]) continue;
		if (ws->los_med[0] > 1e-9f && ws->los_mag[0][k] < 0.20f * ws->los_med[0]) {
			ws->frame_ok[k] = 0U;
			continue;
		}
		const float cr = ws->raw_c0_re[0][k], ci = ws->raw_c0_im[0][k];
		const float mag2 = fmaxf(cr * cr + ci * ci, 1e-18f);
		for (int m = 0; m < n_crs; m++) {
			const float hr = ws->h_re[0][k][m], hi = ws->h_im[0][k][m];
			ws->h_avg_re[m] += (hr * cr + hi * ci) / mag2;
			ws->h_avg_im[m] += (hi * cr - hr * ci) / mag2;
		}
		const float ph = atan2f(ci, cr);
		if (has_prev) {
			float dp = ph - prev_ph;
			if (dp > (float)NS_PI) dp -= (float)NS_TWO_PI;
			if (dp < -(float)NS_PI) dp += (float)NS_TWO_PI;
			ph_s2 += (double)dp * dp;
			n_ph++;
		}
		prev_ph = ph; has_prev = true;
		g_s += (double)ws->los_mag[0][k];
		g_s2 += (double)ws->los_mag[0][k] * ws->los_mag[0][k];
		sinr_s += (double)ws->frame_sinr_db[k];
		nv++;
	}
	finish_avg_pdp(ws, cell, nv);
	out->n_valid = nv;
	out->valid_pct = (n_frames > 0) ? (100.0f * (float)nv / (float)n_frames) : 0.0f;
	out->sinr_db = (nv > 0) ? (float)(sinr_s / (double)nv) : NAN;
	out->lo_ph_rms_rad = (n_ph > 0) ? (float)sqrt(ph_s2 / (double)n_ph) : NAN;
	const double mu_g = (nv > 0) ? (g_s / (double)nv) : 0.0;
	out->los_gain_cv = (nv > 1 && mu_g > 1e-12) ?
		(float)(sqrt(fmax(g_s2 / (double)nv - mu_g * mu_g, 0.0)) / mu_g) : NAN;
}

int noscatter_align_frames(noscatter_ws_t *ws, const novsa_cell_t *cell,
			   int n_frames, noscatter_band_res_t *out)
{
	if (!ws || !cell || !out || !novsa_valid_nprb(cell->nprb)) return -1;
	if (n_frames < 16 || n_frames > NOSCATTER_N_FRAMES) return -1;
	const int ports = (cell->ports >= 2) ? 2 : 1;
	int k0 = -1;
	for (int k = 0; k < n_frames; k++) {
		if (ws->frame_ok[k]) { k0 = k; break; }
	}
	if (k0 < 0) return -2;
	align_pass1(ws, cell, n_frames, ports, k0);
	int nv = 0;
	align_pass2_and_stats(ws, cell, n_frames, ports, &nv,
			      &out->align_rms_ns, &out->sym0_rms_ns);
	if (nv < 8) return -2;
	build_los_and_avg(ws, cell, n_frames, ports, out);
	return (out->n_valid >= 8) ? 0 : -2;
}
