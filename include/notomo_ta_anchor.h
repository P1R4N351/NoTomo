/* SPDX-License-Identifier: AGPL-3.0-or-later */
/* NoTomo v1.1.0: opt-in SoftSIM-gated TA baseline anchor for 2D bistatic tomography. */
#ifndef NOTOMO_TA_ANCHOR_H_
#define NOTOMO_TA_ANCHOR_H_

#include <stdint.h>
#include "softsim_gate.h"

typedef struct {
	uint16_t current_ta;
	float    baseline_m;
	float    half_focal_m;
} notomo_ta_anchor_t;

int notomo_ta_anchor_init(const softsim_gate_t *g, notomo_ta_anchor_t *a, uint16_t rar_ta);
int notomo_ta_anchor_step(const softsim_gate_t *g, notomo_ta_anchor_t *a, uint8_t ta_cmd);

#endif /* NOTOMO_TA_ANCHOR_H_ */
