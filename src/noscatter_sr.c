/* SPDX-License-Identifier: AGPL-3.0-or-later */
/* NoScatter v1.0.0: Sub-Rayleigh FB-ESPRIT (24x24 complex Hermitian Jacobi,
 * Wax-Kailath MDL) + exact-frequency full-18 MHz RELAX ML multipath tomograph
 * and bounds-checked strict RFC-8259 JSON formatter. Zero heap, 0 B .data/.bss. */
#include "noscatter.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

#define NS_TWO_PI 6.28318530717958647692
#define NS_C_MPS  299792458.0

static void analyze_ifft_pdp(const noscatter_ws_t *ws, noscatter_sr_t *sr)
{
	const int nfft = NOSCATTER_CIR_NFFT;
	const double bin_ns = 1.0e9 / ((double)nfft * 90000.0);
	float tmp[NOSCATTER_CIR_NFFT];
	float pk_e = 0.0f;
	int pk_i = 0;
	for (int i = 0; i < nfft; i++) {
		tmp[i] = ws->pdp_avg[i];
		if (tmp[i] > pk_e) { pk_e = tmp[i]; pk_i = i; }
	}
	for (int i = 1; i < nfft; i++) {
		const float key = tmp[i];
		int j = i - 1;
		for (; j >= 0 && tmp[j] > key; j--) tmp[j + 1] = tmp[j];
		tmp[j + 1] = key;
	}
	const float floor_e = fmaxf(tmp[nfft / 2], 1e-18f);
	const float pk_safe = fmaxf(pk_e, 1e-18f);
	sr->pdp_floor_db = 10.0f * log10f(floor_e / pk_safe);
	const float thr = pk_safe * 0.01f;
	double num = 0.0, num2 = 0.0, den = 0.0;
	for (int off = -20; off <= 460; off++) {
		const int idx = (pk_i + off + nfft) & (nfft - 1);
		const float e = ws->pdp_avg[idx];
		if (e >= thr && e > floor_e * 3.0f) {
			const double t = (double)off * bin_ns;
			num += (double)e * t; num2 += (double)e * t * t; den += (double)e;
		}
	}
	const double mu = (den > 0.0) ? (num / den) : 0.0;
	sr->tau_rms_ns = (den > 0.0) ? (float)sqrt(fmax(num2 / den - mu * mu, 0.0)) : 0.0f;
	int nt = 0;
	for (int off = -20; off <= 460 && nt < NOSCATTER_MAX_TAPS; off++) {
		const int idx = (pk_i + off + nfft) & (nfft - 1);
		const int im = (idx + nfft - 1) & (nfft - 1);
		const int ip = (idx + 1) & (nfft - 1);
		const float e = ws->pdp_avg[idx];
		if (e < thr || e <= floor_e * 3.0f || e < ws->pdp_avg[im] || e <= ws->pdp_avg[ip]) continue;
		const float t_ns = (float)((double)off * bin_ns);
		if (nt > 0 && fabsf(t_ns - sr->ifft_taps[nt - 1].tau_ns) < 45.0f) {
			if (e > pk_safe * powf(10.0f, sr->ifft_taps[nt - 1].rel_db * 0.1f)) {
				sr->ifft_taps[nt - 1].tau_ns = t_ns;
				sr->ifft_taps[nt - 1].dist_m = (float)((double)t_ns * 1e-9 * NS_C_MPS);
				sr->ifft_taps[nt - 1].rel_db = 10.0f * log10f(e / pk_safe);
			}
			continue;
		}
		sr->ifft_taps[nt].tau_ns = t_ns;
		sr->ifft_taps[nt].dist_m = (float)((double)t_ns * 1e-9 * NS_C_MPS);
		sr->ifft_taps[nt].rel_db = 10.0f * log10f(e / pk_safe);
		nt++;
	}
	sr->n_taps_ifft = nt;
}

static void build_fb_cov(noscatter_ws_t *ws, int nprb)
{
	const int L = NOSCATTER_ESPRIT_L;
	const int n_snap = nprb - L + 1;
	memset(ws->esprit_r_re, 0, (size_t)(L * L) * sizeof(float));
	memset(ws->esprit_r_im, 0, (size_t)(L * L) * sizeof(float));
	if (n_snap <= 0) return;
	for (int half = 0; half < 2; half++) {
		const int base = half * nprb;
		for (int s = 0; s < n_snap; s++) {
			for (int i = 0; i < L; i++) {
				const float air = ws->h_avg_re[base + s + i];
				const float aii = ws->h_avg_im[base + s + i];
				const float bir = ws->h_avg_re[base + s + L - 1 - i];
				const float bii = -ws->h_avg_im[base + s + L - 1 - i];
				for (int j = 0; j < L; j++) {
					const float ajr = ws->h_avg_re[base + s + j];
					const float aji = ws->h_avg_im[base + s + j];
					const float bjr = ws->h_avg_re[base + s + L - 1 - j];
					const float bji = -ws->h_avg_im[base + s + L - 1 - j];
					const int idx = i * L + j;
					ws->esprit_r_re[idx] += (air * ajr + aii * aji) + (bir * bjr + bii * bji);
					ws->esprit_r_im[idx] += (aii * ajr - air * aji) + (bii * bjr - bir * bji);
				}
			}
		}
	}
	const float inv = 1.0f / (float)(4 * n_snap);
	for (int i = 0; i < L * L; i++) {
		ws->esprit_r_re[i] *= inv;
		ws->esprit_r_im[i] *= inv;
	}
}

static void jacobi_rotate_24(float *rr, float *ri, int p, int q)
{
	const int L = NOSCATTER_ESPRIT_L;
	const float ar = rr[p * L + q], ai = ri[p * L + q];
	const float off = hypotf(ar, ai);
	if (off <= 1e-12f) return;
	const float pr = ar / off, pi = ai / off;
	const float app = rr[p * L + p], aqq = rr[q * L + q];
	const float tau = (aqq - app) / (2.0f * off);
	const float t = (tau >= 0.0f) ? (1.0f / (tau + sqrtf(1.0f + tau * tau))) :
					(-1.0f / (-tau + sqrtf(1.0f + tau * tau)));
	const float c = 1.0f / sqrtf(1.0f + t * t);
	const float s = t * c;
	for (int k = 0; k < L; k++) {
		if (k == p || k == q) continue;
		const float rkp = rr[k * L + p], ikp = ri[k * L + p];
		const float rkq = rr[k * L + q], ikq = ri[k * L + q];
		const float tqr = rkq * pr + ikq * pi;
		const float tqi = ikq * pr - rkq * pi;
		const float npr = c * rkp - s * tqr, npi = c * ikp - s * tqi;
		const float nqr = s * (rkp * pr - ikp * pi) + c * rkq;
		const float nqi = s * (rkp * pi + ikp * pr) + c * ikq;
		rr[k * L + p] = npr; ri[k * L + p] = npi;
		rr[p * L + k] = npr; ri[p * L + k] = -npi;
		rr[k * L + q] = nqr; ri[k * L + q] = nqi;
		rr[q * L + k] = nqr; ri[q * L + k] = -nqi;
	}
	rr[p * L + p] = app - t * off; ri[p * L + p] = 0.0f;
	rr[q * L + q] = aqq + t * off; ri[q * L + q] = 0.0f;
	rr[p * L + q] = 0.0f; ri[p * L + q] = 0.0f;
	rr[q * L + p] = 0.0f; ri[q * L + p] = 0.0f;
}

static void run_fb_esprit_mdl(noscatter_ws_t *ws, int nprb, noscatter_sr_t *sr)
{
	const int L = NOSCATTER_ESPRIT_L;
	build_fb_cov(ws, nprb);
	for (int sw = 0; sw < 16; sw++) {
		float max_off = 0.0f;
		for (int p = 0; p < L; p++) {
			for (int q = p + 1; q < L; q++) {
				const float m = hypotf(ws->esprit_r_re[p * L + q], ws->esprit_r_im[p * L + q]);
				if (m > max_off) max_off = m;
				if (m > 1e-10f) jacobi_rotate_24(ws->esprit_r_re, ws->esprit_r_im, p, q);
			}
		}
		if (max_off <= 1e-9f) break;
	}
	float eigs[NOSCATTER_ESPRIT_L];
	for (int i = 0; i < L; i++) eigs[i] = fmaxf(ws->esprit_r_re[i * L + i], 1e-18f);
	for (int i = 1; i < L; i++) {
		const float key = eigs[i];
		int j = i - 1;
		for (; j >= 0 && eigs[j] < key; j--) eigs[j + 1] = eigs[j];
		eigs[j + 1] = key;
	}
	const float e0 = fmaxf(eigs[0], 1e-18f);
	for (int i = 0; i < NOSCATTER_MAX_TAPS; i++) sr->eig_top[i] = eigs[i] / e0;
	const double k_eff = (double)(2 * (nprb - L + 1));
	int best_p = 1;
	double best_mdl = 1e30;
	for (int k = 1; k <= NOSCATTER_MAX_TAPS; k++) {
		const int m_rem = L - k;
		double log_sum = 0.0, lin_sum = 0.0;
		for (int i = k; i < L; i++) {
			log_sum += log((double)eigs[i]);
			lin_sum += (double)eigs[i];
		}
		const double gm = exp(log_sum / (double)m_rem);
		const double am = lin_sum / (double)m_rem;
		const double ratio = (am > 1e-18) ? fmin(gm / am, 1.0) : 1.0;
		const double mdl = -k_eff * (double)m_rem * log(fmax(ratio, 1e-18)) +
				   0.5 * (double)k * (double)(2 * L - k) * log(fmax(k_eff, 2.0));
		if (mdl < best_mdl) { best_mdl = mdl; best_p = k; }
	}
	sr->p_mdl = best_p;
}

static inline void phasor_init(double f_hz, double tau_s, float *cr, float *ci)
{
	const float a = (float)(NS_TWO_PI * f_hz * tau_s);
	*cr = cosf(a);
	*ci = sinf(a);
}

static void corr_tau_halves(const float *fm, const float *rr, const float *ri,
			    int n_crs, double tau_ns, double *sr_out, double *si_out)
{
	const int nprb = n_crs / 2;
	const double tau_s = tau_ns * 1.0e-9;
	float dc = 0.0f, ds = 0.0f;
	phasor_init(90000.0, tau_s, &dc, &ds);
	double sr = 0.0, si = 0.0;
	for (int h = 0; h < 2; h++) {
		const int base = h * nprb;
		float wr = 0.0f, wi = 0.0f;
		phasor_init((double)fm[base], tau_s, &wr, &wi);
		for (int i = 0; i < nprb; i++) {
			const int m = base + i;
			sr += (double)rr[m] * wr - (double)ri[m] * wi;
			si += (double)rr[m] * wi + (double)ri[m] * wr;
			const float nr = wr * dc - wi * ds;
			wi = wr * ds + wi * dc;
			wr = nr;
		}
	}
	*sr_out = sr;
	*si_out = si;
}

static void sub_tap_halves(const float *fm, float *rr, float *ri,
			   int n_crs, double tau_ns, float aq_r, float aq_i)
{
	const int nprb = n_crs / 2;
	const double tau_s = -tau_ns * 1.0e-9;
	float dc = 0.0f, ds = 0.0f;
	phasor_init(90000.0, tau_s, &dc, &ds);
	for (int h = 0; h < 2; h++) {
		const int base = h * nprb;
		float wr = 0.0f, wi = 0.0f;
		phasor_init((double)fm[base], tau_s, &wr, &wi);
		for (int i = 0; i < nprb; i++) {
			const int m = base + i;
			rr[m] -= aq_r * wr - aq_i * wi;
			ri[m] -= aq_r * wi + aq_i * wr;
			const float nr = wr * dc - wi * ds;
			wi = wr * ds + wi * dc;
			wr = nr;
		}
	}
}

static float score_tau(const float *fm, const float *rr, const float *ri,
		       int n_crs, double tau_ns)
{
	double sr = 0.0, si = 0.0;
	corr_tau_halves(fm, rr, ri, n_crs, tau_ns, &sr, &si);
	return (float)(sr * sr + si * si);
}

static double refine_tau_gs(const float *fm, const float *rr, const float *ri,
			    int n_crs, double a, double b)
{
	const double phi = 0.6180339887498948482;
	double x1 = b - phi * (b - a), x2 = a + phi * (b - a);
	float f1 = score_tau(fm, rr, ri, n_crs, x1);
	float f2 = score_tau(fm, rr, ri, n_crs, x2);
	for (int it = 0; it < 14; it++) {
		if (f1 < f2) {
			a = x1; x1 = x2; f1 = f2;
			x2 = a + phi * (b - a);
			f2 = score_tau(fm, rr, ri, n_crs, x2);
		} else {
			b = x2; x2 = x1; f2 = f1;
			x1 = b - phi * (b - a);
			f1 = score_tau(fm, rr, ri, n_crs, x1);
		}
	}
	return 0.5 * (a + b);
}

static double find_best_tau(const float *fm, const float *rr, const float *ri,
			    int n_crs, double lo, double hi, double step)
{
	double best_t = lo;
	float best_s = -1.0f;
	for (double t = lo; t <= hi; t += step) {
		const float s = score_tau(fm, rr, ri, n_crs, t);
		if (s > best_s) { best_s = s; best_t = t; }
	}
	return refine_tau_gs(fm, rr, ri, n_crs, best_t - step, best_t + step);
}

static void proj_amp(const float *fm, const float *rr, const float *ri,
		     int n_crs, double tau_ns, float *ar_out, float *ai_out)
{
	double sr = 0.0, si = 0.0;
	corr_tau_halves(fm, rr, ri, n_crs, tau_ns, &sr, &si);
	*ar_out = (float)(sr / (double)n_crs);
	*ai_out = (float)(si / (double)n_crs);
}

static bool solve_herm_chol(int p, const double gr[6][6], const double gi[6][6],
			    const double br[6], const double bi[6],
			    float ar[6], float ai[6])
{
	double lr[6][6] = {{ 0 }}, li[6][6] = {{ 0 }};
	for (int i = 0; i < p; i++) {
		for (int j = 0; j <= i; j++) {
			double sr = gr[i][j], si = gi[i][j];
			for (int k = 0; k < j; k++) {
				sr -= lr[i][k] * lr[j][k] + li[i][k] * li[j][k];
				si -= li[i][k] * lr[j][k] - lr[i][k] * li[j][k];
			}
			if (i == j) {
				if (sr <= 1e-6) return false;
				lr[i][j] = sqrt(sr); li[i][j] = 0.0;
			} else {
				lr[i][j] = sr / lr[j][j];
				li[i][j] = si / lr[j][j];
			}
		}
	}
	double yr[6] = { 0 }, yi[6] = { 0 };
	for (int i = 0; i < p; i++) {
		double sr = br[i], si = bi[i];
		for (int k = 0; k < i; k++) {
			sr -= lr[i][k] * yr[k] - li[i][k] * yi[k];
			si -= lr[i][k] * yi[k] + li[i][k] * yr[k];
		}
		yr[i] = sr / lr[i][i]; yi[i] = si / lr[i][i];
	}
	for (int i = p - 1; i >= 0; i--) {
		double sr = yr[i], si = yi[i];
		for (int k = i + 1; k < p; k++) {
			sr -= lr[k][i] * yr[k] + li[k][i] * yi[k];
			si -= lr[k][i] * yi[k] - li[k][i] * yr[k];
		}
		yr[i] = sr / lr[i][i]; yi[i] = si / lr[i][i];
		ar[i] = (float)yr[i]; ai[i] = (float)yi[i];
	}
	return true;
}

static double sum_phasor_halves(const float *fm, int n_crs, double dt_s, double *si_out)
{
	const int nprb = n_crs / 2;
	float dc = 0.0f, ds = 0.0f;
	phasor_init(90000.0, dt_s, &dc, &ds);
	double sr = 0.0, si = 0.0;
	for (int h = 0; h < 2; h++) {
		float wr = 0.0f, wi = 0.0f;
		phasor_init((double)fm[h * nprb], dt_s, &wr, &wi);
		for (int i = 0; i < nprb; i++) {
			sr += (double)wr; si += (double)wi;
			const float nr = wr * dc - wi * ds;
			wi = wr * ds + wi * dc; wr = nr;
		}
	}
	*si_out = si;
	return sr;
}

static bool solve_ls_taps(const noscatter_ws_t *ws, int n_crs, int p,
			  const double tau[6], float ar[6], float ai[6],
			  double *err_out)
{
	double gr[6][6] = {{ 0 }}, gi[6][6] = {{ 0 }};
	double br[6] = { 0 }, bi[6] = { 0 };
	for (int i = 0; i < p; i++) {
		for (int j = i; j < p; j++) {
			double si = 0.0;
			const double sr = sum_phasor_halves(ws->relax_fm, n_crs, (tau[i] - tau[j]) * 1.0e-9, &si);
			gr[i][j] = sr; gi[i][j] = si;
			gr[j][i] = sr; gi[j][i] = -si;
		}
		corr_tau_halves(ws->relax_fm, ws->h_avg_re, ws->h_avg_im, n_crs, tau[i], &br[i], &bi[i]);
	}
	if (!solve_herm_chol(p, gr, gi, br, bi, ar, ai)) return false;
	float rr[NOSCATTER_MAX_CRS], ri[NOSCATTER_MAX_CRS];
	memcpy(rr, ws->h_avg_re, (size_t)n_crs * sizeof(float));
	memcpy(ri, ws->h_avg_im, (size_t)n_crs * sizeof(float));
	for (int i = 0; i < p; i++) sub_tap_halves(ws->relax_fm, rr, ri, n_crs, tau[i], ar[i], ai[i]);
	double err = 0.0;
	for (int m = 0; m < n_crs; m++) err += (double)rr[m] * rr[m] + (double)ri[m] * ri[m];
	*err_out = err;
	return true;
}

static bool taps_valid(int p, const double tau[6], const float ar[6], const float ai[6])
{
	float max_e = 0.0f, min_e = 1e30f;
	for (int i = 0; i < p; i++) {
		const float e = ar[i] * ar[i] + ai[i] * ai[i];
		if (e > max_e) max_e = e;
		if (e < min_e) min_e = e;
		for (int j = i + 1; j < p; j++) {
			if (fabs(tau[i] - tau[j]) < 10.0) return false;
		}
	}
	return (max_e > 1e-18f && min_e >= max_e * 0.00398107f);
}

static void relax_refine_all(noscatter_ws_t *ws, int n_crs, int p,
			     double tau[6], float ar[6], float ai[6])
{
	double err_tmp = 0.0;
	for (int sw = 0; sw < 32; sw++) {
		for (int idx = 0; idx < p; idx++) {
			memcpy(ws->relax_t_re, ws->h_avg_re, (size_t)n_crs * sizeof(float));
			memcpy(ws->relax_t_im, ws->h_avg_im, (size_t)n_crs * sizeof(float));
			for (int q = 0; q < p; q++) {
				if (q == idx) continue;
				sub_tap_halves(ws->relax_fm, ws->relax_t_re, ws->relax_t_im,
					       n_crs, tau[q], ar[q], ai[q]);
			}
			tau[idx] = find_best_tau(ws->relax_fm, ws->relax_t_re, ws->relax_t_im,
						 n_crs, tau[idx] - 30.0, tau[idx] + 30.0, 3.0);
			proj_amp(ws->relax_fm, ws->relax_t_re, ws->relax_t_im,
				 n_crs, tau[idx], &ar[idx], &ai[idx]);
		}
		if (p >= 2) (void)solve_ls_taps(ws, n_crs, p, tau, ar, ai, &err_tmp);
	}
}

static void relax_pack_sorted(int best_p, const double best_tau[6],
			      const float best_ar[6], const float best_ai[6],
			      double best_err, double e_tot, noscatter_sr_t *sr)
{
	int max_i = 0;
	float max_e = -1.0f;
	for (int i = 0; i < best_p; i++) {
		const float e = best_ar[i] * best_ar[i] + best_ai[i] * best_ai[i];
		if (e > max_e) { max_e = e; max_i = i; }
	}
	const double t0 = best_tau[max_i];
	for (int i = 0; i < best_p; i++) {
		sr->relax_taps[i].tau_ns = (float)(best_tau[i] - t0);
		sr->relax_taps[i].dist_m = (float)((best_tau[i] - t0) * 1.0e-9 * NS_C_MPS);
		const float e = best_ar[i] * best_ar[i] + best_ai[i] * best_ai[i];
		sr->relax_taps[i].rel_db = 10.0f * log10f(fmaxf(e, 1e-18f) / fmaxf(max_e, 1e-18f));
	}
	for (int i = 1; i < best_p; i++) {
		const noscatter_tap_t key = sr->relax_taps[i];
		int j = i - 1;
		for (; j >= 0 && sr->relax_taps[j].tau_ns > key.tau_ns; j--) {
			sr->relax_taps[j + 1] = sr->relax_taps[j];
		}
		sr->relax_taps[j + 1] = key;
	}
	sr->n_taps_relax = best_p;
	sr->min_sep_ns = NAN;
	if (best_p >= 2) {
		float ms = 1e9f;
		for (int i = 1; i < best_p; i++) {
			const float sep = sr->relax_taps[i].tau_ns - sr->relax_taps[i - 1].tau_ns;
			if (sep < ms) ms = sep;
		}
		sr->min_sep_ns = ms;
	}
	sr->resid_db = 10.0f * log10f((float)(fmax(best_err, 1e-18) / fmax(e_tot, 1e-18)));
}

static void run_relax_sr(noscatter_ws_t *ws, const novsa_cell_t *cell, noscatter_sr_t *sr)
{
	const int n_crs = 2 * cell->nprb;
	const int sh0 = noscatter_crs_shift(0, 0, cell->pci);
	double e_tot = 0.0;
	for (int m = 0; m < n_crs; m++) {
		ws->relax_fm[m] = (float)noscatter_crs_sc_hz(6 * m + sh0, cell->nprb);
		e_tot += (double)ws->h_avg_re[m] * ws->h_avg_re[m] +
			 (double)ws->h_avg_im[m] * ws->h_avg_im[m];
	}
	double tau[6] = { 0 }, best_tau[6] = { 0 };
	float ar[6] = { 0 }, ai[6] = { 0 }, best_ar[6] = { 0 }, best_ai[6] = { 0 };
	int best_p = 1;
	double prev_err = fmax(e_tot, 1e-18), best_err = prev_err;
	for (int p = 1; p <= NOSCATTER_MAX_TAPS; p++) {
		for (int m = 0; m < n_crs; m++) {
			ws->relax_r_re[m] = ws->h_avg_re[m];
			ws->relax_r_im[m] = ws->h_avg_im[m];
		}
		for (int q = 0; q < p - 1; q++) {
			sub_tap_halves(ws->relax_fm, ws->relax_r_re, ws->relax_r_im,
				       n_crs, tau[q], ar[q], ai[q]);
		}
		tau[p - 1] = find_best_tau(ws->relax_fm, ws->relax_r_re, ws->relax_r_im,
					   n_crs, -150.0, 2500.0, 15.0);
		proj_amp(ws->relax_fm, ws->relax_r_re, ws->relax_r_im,
			 n_crs, tau[p - 1], &ar[p - 1], &ai[p - 1]);
		relax_refine_all(ws, n_crs, p, tau, ar, ai);
		double err_p = prev_err;
		if (!solve_ls_taps(ws, n_crs, p, tau, ar, ai, &err_p)) break;
		if (p > 1) {
			if (!taps_valid(p, tau, ar, ai)) break;
			const double bic_d = (double)n_crs * log(fmax(err_p, 1e-18) / fmax(prev_err, 1e-18)) +
					     3.0 * log((double)n_crs);
			if (err_p >= 0.80 * prev_err || bic_d >= -6.0) break;
		}
		best_p = p; best_err = err_p; prev_err = err_p;
		memcpy(best_tau, tau, sizeof(tau));
		memcpy(best_ar, ar, sizeof(ar));
		memcpy(best_ai, ai, sizeof(ai));
	}
	relax_pack_sorted(best_p, best_tau, best_ar, best_ai, best_err, e_tot, sr);
}

void noscatter_run_sr(noscatter_ws_t *ws, const novsa_cell_t *cell, noscatter_sr_t *sr)
{
	if (!ws || !cell || !sr) return;
	memset(sr, 0, sizeof(*sr));
	sr->min_sep_ns = NAN;
	analyze_ifft_pdp(ws, sr);
	run_fb_esprit_mdl(ws, cell->nprb, sr);
	run_relax_sr(ws, cell, sr);
}

int noscatter_analyze_band(noscatter_ws_t *ws, const novsa_cell_t *cell,
			   uint32_t carrier_khz, int n_frames,
			   double frame_dt_s, noscatter_band_res_t *out)
{
	if (!ws || !cell || !out || !novsa_valid_nprb(cell->nprb)) return -1;
	if (n_frames < 16 || n_frames > NOSCATTER_N_FRAMES || frame_dt_s <= 0.0) return -1;
	memset(out, 0, sizeof(*out));
	out->carrier_khz = carrier_khz;
	out->pci = cell->pci;
	out->nprb = cell->nprb;
	out->ports = (cell->ports >= 2) ? 2 : 1;
	out->tdd = cell->tdd;
	out->n_frames = n_frames;
	if (noscatter_align_frames(ws, cell, n_frames, out) != 0) return -2;
	noscatter_run_sr(ws, cell, &out->sr);
	noscatter_run_dd(ws, cell, n_frames, frame_dt_s, out);
	out->ok = true;
	return 0;
}

static int j_str(char *buf, int max_len, int pos, const char *s)
{
	if (pos < 0 || pos >= max_len) return -1;
	const int w = snprintf(buf + pos, (size_t)(max_len - pos), "%s", s);
	if (w < 0 || pos + w >= max_len) return -1;
	return pos + w;
}

static int j_opt_f(char *buf, int max_len, int pos, float v, int dec)
{
	if (pos < 0 || pos >= max_len) return -1;
	if (!isfinite(v)) return j_str(buf, max_len, pos, "null");
	const int w = snprintf(buf + pos, (size_t)(max_len - pos), "%.*f", dec, (double)v);
	if (w < 0 || pos + w >= max_len) return -1;
	return pos + w;
}

static int j_int(char *buf, int max_len, int pos, long v)
{
	if (pos < 0 || pos >= max_len) return -1;
	const int w = snprintf(buf + pos, (size_t)(max_len - pos), "%ld", v);
	if (w < 0 || pos + w >= max_len) return -1;
	return pos + w;
}

static int j_taps(char *buf, int max_len, int pos, const noscatter_tap_t *t, int n)
{
	pos = j_str(buf, max_len, pos, "[");
	for (int i = 0; i < n; i++) {
		if (i > 0) pos = j_str(buf, max_len, pos, ",");
		pos = j_str(buf, max_len, pos, "{\"ns\":");
		pos = j_opt_f(buf, max_len, pos, t[i].tau_ns, 2);
		pos = j_str(buf, max_len, pos, ",\"m\":");
		pos = j_opt_f(buf, max_len, pos, t[i].dist_m, 2);
		pos = j_str(buf, max_len, pos, ",\"db\":");
		pos = j_opt_f(buf, max_len, pos, t[i].rel_db, 2);
		pos = j_str(buf, max_len, pos, "}");
	}
	return j_str(buf, max_len, pos, "]");
}

static int j_dd_block(char *buf, int max_len, int pos, const noscatter_dd_t *d)
{
	pos = j_str(buf, max_len, pos, ",\"dd\":{\"k_ratio_db\":");
	pos = j_opt_f(buf, max_len, pos, d->k_dd_ratio_db, 2);
	pos = j_str(buf, max_len, pos, ",\"k_phase_db\":");
	pos = j_opt_f(buf, max_len, pos, d->k_dd_phase_db, 2);
	pos = j_str(buf, max_len, pos, ",\"nu_rms_ratio_hz\":");
	pos = j_opt_f(buf, max_len, pos, d->nu_rms_ratio_hz, 3);
	pos = j_str(buf, max_len, pos, ",\"nu_rms_phase_hz\":");
	pos = j_opt_f(buf, max_len, pos, d->nu_rms_phase_hz, 3);
	pos = j_str(buf, max_len, pos, d->dyn_ratio_det ? ",\"dyn_ratio_det\":true" : ",\"dyn_ratio_det\":false");
	pos = j_str(buf, max_len, pos, ",\"dyn_ratio_hz\":"); pos = j_opt_f(buf, max_len, pos, d->dyn_ratio_hz, 3);
	pos = j_str(buf, max_len, pos, ",\"dyn_ratio_ns\":"); pos = j_opt_f(buf, max_len, pos, d->dyn_ratio_ns, 2);
	pos = j_str(buf, max_len, pos, ",\"dyn_ratio_snr_db\":"); pos = j_opt_f(buf, max_len, pos, d->dyn_ratio_snr_db, 2);
	pos = j_str(buf, max_len, pos, d->dyn_phase_det ? ",\"dyn_phase_det\":true" : ",\"dyn_phase_det\":false");
	pos = j_str(buf, max_len, pos, ",\"dyn_phase_hz\":"); pos = j_opt_f(buf, max_len, pos, d->dyn_phase_hz, 3);
	pos = j_str(buf, max_len, pos, ",\"dyn_phase_ns\":"); pos = j_opt_f(buf, max_len, pos, d->dyn_phase_ns, 2);
	pos = j_str(buf, max_len, pos, ",\"dyn_phase_snr_db\":"); pos = j_opt_f(buf, max_len, pos, d->dyn_phase_snr_db, 2);
	pos = j_str(buf, max_len, pos, ",\"rho_1s\":"); pos = j_opt_f(buf, max_len, pos, d->rho_1s, 4);
	pos = j_str(buf, max_len, pos, ",\"rho_2s\":"); pos = j_opt_f(buf, max_len, pos, d->rho_2s, 4);
	pos = j_str(buf, max_len, pos, ",\"rho_5s\":"); pos = j_opt_f(buf, max_len, pos, d->rho_5s, 4);
	pos = j_str(buf, max_len, pos, ",\"rho_8s\":"); pos = j_opt_f(buf, max_len, pos, d->rho_8s, 4);
	pos = j_str(buf, max_len, pos, ",\"tc_50_s\":"); pos = j_opt_f(buf, max_len, pos, d->tc_50_s, 3);
	pos = j_str(buf, max_len, pos, d->xport_det ? ",\"xport_det\":true" : ",\"xport_det\":false");
	pos = j_str(buf, max_len, pos, ",\"xport_hz\":"); pos = j_opt_f(buf, max_len, pos, d->xport_hz, 3);
	pos = j_str(buf, max_len, pos, ",\"xport_ns\":"); pos = j_opt_f(buf, max_len, pos, d->xport_ns, 2);
	pos = j_str(buf, max_len, pos, ",\"xport_snr_db\":"); pos = j_opt_f(buf, max_len, pos, d->xport_snr_db, 2);
	pos = j_str(buf, max_len, pos, ",\"xport_p0_snr_db\":"); pos = j_opt_f(buf, max_len, pos, d->xport_p0_snr_db, 2);
	pos = j_str(buf, max_len, pos, ",\"xport_p1_snr_db\":"); pos = j_opt_f(buf, max_len, pos, d->xport_p1_snr_db, 2);
	pos = j_str(buf, max_len, pos, ",\"xport_amp_db\":"); pos = j_opt_f(buf, max_len, pos, d->xport_amp_db, 2);
	pos = j_str(buf, max_len, pos, ",\"xport_phase_deg\":"); pos = j_opt_f(buf, max_len, pos, d->xport_phase_deg, 2);
	return j_str(buf, max_len, pos, "}");
}

static int j_stft_block(char *buf, int max_len, int pos, const noscatter_band_res_t *r)
{
	pos = j_str(buf, max_len, pos, ",\"slices\":[");
	for (int i = 0; i < r->n_slices; i++) {
		if (i > 0) pos = j_str(buf, max_len, pos, ",");
		pos = j_str(buf, max_len, pos, "{\"t\":"); pos = j_opt_f(buf, max_len, pos, r->slices[i].t_s, 2);
		pos = j_str(buf, max_len, pos, ",\"hz\":"); pos = j_opt_f(buf, max_len, pos, r->slices[i].peak_hz, 2);
		pos = j_str(buf, max_len, pos, ",\"snr\":"); pos = j_opt_f(buf, max_len, pos, r->slices[i].peak_snr_db, 2);
		pos = j_str(buf, max_len, pos, ",\"ns\":"); pos = j_opt_f(buf, max_len, pos, r->slices[i].best_d_ns, 1);
		pos = j_str(buf, max_len, pos, "}");
	}
	pos = j_str(buf, max_len, pos, "],\"tracks\":[");
	for (int i = 0; i < r->n_tracks; i++) {
		if (i > 0) pos = j_str(buf, max_len, pos, ",");
		pos = j_str(buf, max_len, pos, "{\"t0\":"); pos = j_opt_f(buf, max_len, pos, r->tracks[i].t_start_s, 2);
		pos = j_str(buf, max_len, pos, ",\"t1\":"); pos = j_opt_f(buf, max_len, pos, r->tracks[i].t_end_s, 2);
		pos = j_str(buf, max_len, pos, ",\"dur\":"); pos = j_opt_f(buf, max_len, pos, r->tracks[i].dur_s, 2);
		pos = j_str(buf, max_len, pos, ",\"hz\":"); pos = j_opt_f(buf, max_len, pos, r->tracks[i].nu_mean_hz, 2);
		pos = j_str(buf, max_len, pos, ",\"slope\":"); pos = j_opt_f(buf, max_len, pos, r->tracks[i].nu_slope_hz_s, 2);
		pos = j_str(buf, max_len, pos, ",\"snr\":"); pos = j_opt_f(buf, max_len, pos, r->tracks[i].peak_snr_db, 2);
		pos = j_str(buf, max_len, pos, ",\"ns\":"); pos = j_opt_f(buf, max_len, pos, r->tracks[i].delay_ns, 1);
		pos = j_str(buf, max_len, pos, "}");
	}
	return j_str(buf, max_len, pos, "]");
}

int noscatter_format_band_json(const noscatter_band_res_t *r, char *buf, int max_len)
{
	if (!r || !buf || max_len < 64) return -1;
	int p = 0;
	p = j_str(buf, max_len, p, r->ok ? "{\"ok\":true" : "{\"ok\":false");
	p = j_str(buf, max_len, p, ",\"ver\":\"" NOSCATTER_VERSION "\",\"f_khz\":"); p = j_int(buf, max_len, p, (long)r->carrier_khz);
	p = j_str(buf, max_len, p, ",\"pci\":"); p = j_int(buf, max_len, p, r->pci);
	p = j_str(buf, max_len, p, ",\"nprb\":"); p = j_int(buf, max_len, p, r->nprb);
	p = j_str(buf, max_len, p, ",\"ports\":"); p = j_int(buf, max_len, p, r->ports);
	p = j_str(buf, max_len, p, r->tdd ? ",\"tdd\":true" : ",\"tdd\":false");
	p = j_str(buf, max_len, p, ",\"gain\":"); p = j_int(buf, max_len, p, r->gain);
	p = j_str(buf, max_len, p, ",\"corr_ppb\":"); p = j_int(buf, max_len, p, (long)r->corr_ppb);
	p = j_str(buf, max_len, p, ",\"n_frames\":"); p = j_int(buf, max_len, p, r->n_frames);
	p = j_str(buf, max_len, p, ",\"n_valid\":"); p = j_int(buf, max_len, p, r->n_valid);
	p = j_str(buf, max_len, p, ",\"valid_pct\":"); p = j_opt_f(buf, max_len, p, r->valid_pct, 2);
	p = j_str(buf, max_len, p, ",\"cap_ms\":"); p = j_opt_f(buf, max_len, p, r->cap_ms, 1);
	p = j_str(buf, max_len, p, ",\"dsp_ms_avg\":"); p = j_opt_f(buf, max_len, p, r->dsp_ms_avg, 2);
	p = j_str(buf, max_len, p, ",\"dsp_ms_max\":"); p = j_opt_f(buf, max_len, p, r->dsp_ms_max, 2);
	p = j_str(buf, max_len, p, ",\"sinr_db\":"); p = j_opt_f(buf, max_len, p, r->sinr_db, 2);
	p = j_str(buf, max_len, p, ",\"sym0_rms_ns\":"); p = j_opt_f(buf, max_len, p, r->sym0_rms_ns, 3);
	p = j_str(buf, max_len, p, ",\"align_rms_ns\":"); p = j_opt_f(buf, max_len, p, r->align_rms_ns, 4);
	p = j_str(buf, max_len, p, ",\"lo_ph_rms_rad\":"); p = j_opt_f(buf, max_len, p, r->lo_ph_rms_rad, 3);
	p = j_str(buf, max_len, p, ",\"los_gain_cv\":"); p = j_opt_f(buf, max_len, p, r->los_gain_cv, 4);
	p = j_str(buf, max_len, p, ",\"sr\":{\"floor_db\":"); p = j_opt_f(buf, max_len, p, r->sr.pdp_floor_db, 2);
	p = j_str(buf, max_len, p, ",\"tau_rms_ns\":"); p = j_opt_f(buf, max_len, p, r->sr.tau_rms_ns, 2);
	p = j_str(buf, max_len, p, ",\"p_mdl\":"); p = j_int(buf, max_len, p, r->sr.p_mdl);
	p = j_str(buf, max_len, p, ",\"eig\":[");
	for (int i = 0; i < NOSCATTER_MAX_TAPS; i++) {
		if (i > 0) p = j_str(buf, max_len, p, ",");
		p = j_opt_f(buf, max_len, p, r->sr.eig_top[i], 4);
	}
	p = j_str(buf, max_len, p, "],\"min_sep_ns\":"); p = j_opt_f(buf, max_len, p, r->sr.min_sep_ns, 2);
	p = j_str(buf, max_len, p, ",\"resid_db\":"); p = j_opt_f(buf, max_len, p, r->sr.resid_db, 2);
	p = j_str(buf, max_len, p, ",\"ifft_taps\":"); p = j_taps(buf, max_len, p, r->sr.ifft_taps, r->sr.n_taps_ifft);
	p = j_str(buf, max_len, p, ",\"relax_taps\":"); p = j_taps(buf, max_len, p, r->sr.relax_taps, r->sr.n_taps_relax);
	p = j_str(buf, max_len, p, "}");
	p = j_dd_block(buf, max_len, p, &r->dd);
	p = j_stft_block(buf, max_len, p, r);
	return j_str(buf, max_len, p, "}");
}
