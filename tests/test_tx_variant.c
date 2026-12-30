/* SPDX-License-Identifier: AGPL-3.0-or-later */
/* Host verification for SoftSIM-gated RX/TX variant (synthetic dummy TLV only). */
#include <errno.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "softsim_gate.h"
#include "notomo_ta_anchor.h"

static const char DUMMY_TLV[] =
    "0112080910101000000010"
    "021498000000000000000001"
    "032011111111111111111111111111111111"
    "042022222222222222222222222222222222"
    "050400000000";

static int g_fails;
static void chk(bool ok, const char *msg)
{
    printf("  %-56s %s\n", msg, ok ? "ok" : "FAIL");
    if (!ok) g_fails++;
}
static bool nearf(float a, float b, float tol) { return fabsf(a - b) <= tol; }

int main(void)
{

    softsim_gate_t g = {0};
    notomo_ta_anchor_t a = {0};
    chk(notomo_ta_anchor_init(&g, &a, 24) == -EACCES, "unarmed gate rejects init");
    chk(softsim_gate_load_hex(&g, DUMMY_TLV, sizeof(DUMMY_TLV) - 1U) == 0, "valid dummy TLV arms gate");
    chk(notomo_ta_anchor_init(&g, &a, 24) == 0, "TA=24 anchor init");
    chk(nearf(a.baseline_m, 1873.70f, 0.2f) && nearf(a.half_focal_m, 936.85f, 0.2f), "half focal = L/2");
    chk(notomo_ta_anchor_step(&g, &a, 30) == 0 && a.current_ta == 23, "TA cmd 30 -> TA=23");
    softsim_gate_clear(&g);
    chk(notomo_ta_anchor_step(&g, &a, 31) == -EACCES, "clear disarms gate");
    printf("NoTomo_TX_VARIANT_TEST fails=%d\n", g_fails);
    return g_fails ? 1 : 0;
}
