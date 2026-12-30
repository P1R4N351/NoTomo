/* SPDX-License-Identifier: AGPL-3.0-or-later */
/* Pure host-testable SenseCAP Watcher ota_2 trial-slot safety contract (seq=148).
 * Zero ESP-IDF / FreeRTOS dependencies; NASA Power-of-Ten compliant. */
#ifndef WATCHER_TRIAL_MODEL_H_
#define WATCHER_TRIAL_MODEL_H_

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <string.h>

#define WT_SWAP_NS              "sdr_swap"
#define WT_JOB_MAGIC            0x53445231U /* "SDR1" */

#define WT_KEY_MAGIC            "job_magic"
#define WT_KEY_MODE             "mode"
#define WT_KEY_DUR_S            "duration_s"
#define WT_KEY_BAND             "band"
#define WT_KEY_SEQ              "seq"
#define WT_KEY_RET_SUBTYPE      "ret_subtype"
#define WT_KEY_RET_ADDR         "ret_addr"
#define WT_KEY_LAST_JSON        "last_json"

#define WT_OTA0_SUBTYPE         0x10U
#define WT_OTA0_ADDR            0x200000U
#define WT_OTA1_SUBTYPE         0x11U
#define WT_OTA1_ADDR            0x800000U
#define WT_OTA2_SUBTYPE         0x12U
#define WT_OTA2_ADDR            0x1E00000U

#define WT_CANARY               "PIRANESI_TRIAL_SLOT_AUTO_RETURN_V2"
#define WT_CANARY_LEN           34U
#define WT_EXPECTED_OS_PROJECT  "xiaozhi"

#define WT_TCA9555_ADDR         0x21U
#define WT_TCA9555_REG_INPUT    0x00U
#define WT_TCA9555_REG_OUTPUT   0x02U
#define WT_TCA9555_REG_DIR      0x06U
#define WT_EXP_BIT_SD_DET       (1U << 4)
#define WT_EXP_BIT_PWR_SDCARD   (1U << 8)
#define WT_EXP_BIT_PWR_SYSTEM   (1U << 10)

#define WT_MIN_DUR_S            30U
#define WT_MAX_DUR_S            240U
#define WT_DEF_DUR_S            210U
#define WT_LAST_JSON_MAX        1024U

static inline bool wt_validate_seq(uint32_t seq)
{
	return seq != 0U;
}

static inline bool wt_validate_running_slot(uint8_t subtype, uint32_t addr)
{
	return subtype == WT_OTA2_SUBTYPE && addr == WT_OTA2_ADDR;
}

/* ESP-IDF 6.1.1 esp_ota_mark_app_invalid_rollback_and_reboot() invalidates the
 * highest active otadata entry, NOT necessarily the executing partition. */
static inline bool wt_can_mark_invalid(uint8_t run_sub, uint32_t run_addr,
				       uint8_t boot_sub, uint32_t boot_addr)
{
	return wt_validate_running_slot(run_sub, run_addr) &&
	       wt_validate_running_slot(boot_sub, boot_addr);
}

static inline bool wt_validate_return_slot(uint32_t job_magic,
					   uint8_t ret_subtype,
					   uint32_t ret_addr,
					   uint32_t part_addr,
					   const char *part_proj)
{
	if (job_magic != WT_JOB_MAGIC) return false;
	const bool ok0 = (ret_subtype == WT_OTA0_SUBTYPE && ret_addr == WT_OTA0_ADDR);
	const bool ok1 = (ret_subtype == WT_OTA1_SUBTYPE && ret_addr == WT_OTA1_ADDR);
	if (!ok0 && !ok1) return false;
	if (part_addr != ret_addr) return false;
	if (!part_proj) return false;
	return strcmp(part_proj, WT_EXPECTED_OS_PROJECT) == 0;
}

static inline void wt_tca9555_latch_plan(uint16_t cur_out, uint16_t cur_dir,
					 uint16_t *new_out, uint16_t *new_dir)
{
	const uint16_t mask = (uint16_t)(WT_EXP_BIT_PWR_SYSTEM | WT_EXP_BIT_PWR_SDCARD);
	if (new_out) *new_out = (uint16_t)(cur_out | mask);
	if (new_dir) *new_dir = (uint16_t)(cur_dir & (uint16_t)(~mask));
}

static inline uint16_t wt_clamp_dur_s(uint16_t dur_s)
{
	if (dur_s == 0U) return (uint16_t)WT_DEF_DUR_S;
	if (dur_s < WT_MIN_DUR_S) return (uint16_t)WT_MIN_DUR_S;
	if (dur_s > WT_MAX_DUR_S) return (uint16_t)WT_MAX_DUR_S;
	return dur_s;
}

typedef struct {
	size_t pos;
	bool   found;
} wt_canary_scan_t;

static inline void wt_canary_init(wt_canary_scan_t *st)
{
	if (!st) return;
	st->pos = 0U;
	st->found = false;
}

static inline bool wt_canary_feed(wt_canary_scan_t *st, const uint8_t *buf, size_t len)
{
	static const char pat[] = WT_CANARY;
	if (!st || !buf) return false;
	if (st->found) return true;
	for (size_t i = 0U; i < len; i++) {
		const char c = (char)buf[i];
		if (c == pat[st->pos]) {
			st->pos++;
			if (st->pos == WT_CANARY_LEN) {
				st->found = true;
				return true;
			}
		} else {
			st->pos = (c == pat[0]) ? 1U : 0U;
		}
	}
	return false;
}

#endif /* WATCHER_TRIAL_MODEL_H_ */
