/* SPDX-License-Identifier: AGPL-3.0-or-later */
/* NoTomo v1.1.0: live TA baseline anchor for ellipsoid backprojector (0 B .data/.bss). */
#include "notomo_ta_anchor.h"

#include <errno.h>

int notomo_ta_anchor_init(const softsim_gate_t *g, notomo_ta_anchor_t *a, uint16_t rar_ta)
{
	const int rc = softsim_gate_require_tx(g);
	if (rc != 0) return rc;
	if (!a || rar_ta > 1282U) return -EINVAL;
	a->current_ta = rar_ta;
	a->baseline_m = softsim_ta_to_range_m(rar_ta);
	a->half_focal_m = 0.5f * a->baseline_m;
	return 0;
}

int notomo_ta_anchor_step(const softsim_gate_t *g, notomo_ta_anchor_t *a, uint8_t ta_cmd)
{
	const int rc = softsim_gate_require_tx(g);
	if (rc != 0) return rc;
	if (!a || ta_cmd > 63U) return -EINVAL;
	a->current_ta = softsim_apply_ta_cmd(a->current_ta, ta_cmd);
	a->baseline_m = softsim_ta_to_range_m(a->current_ta);
	a->half_focal_m = 0.5f * a->baseline_m;
	return 0;
}
