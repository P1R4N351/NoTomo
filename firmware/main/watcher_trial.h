/* SPDX-License-Identifier: AGPL-3.0-or-later */
/* SenseCAP Watcher ota_2 fail-closed trial runtime header (seq=148). */
#ifndef WATCHER_TRIAL_H_
#define WATCHER_TRIAL_H_

#include <stdbool.h>
#include <stdint.h>

#include "watcher_trial_model.h"

#if defined(SDR_BOARD_WATCHER) && SDR_BOARD_WATCHER

#include "esp_partition.h"
#include "esp_timer.h"

typedef struct {
	const esp_partition_t *ret_part;
	esp_timer_handle_t     wd_timer;
	int64_t                t_start_us;
	int64_t                deadline_us;
	uint32_t               seq;
	uint8_t                mode;
	uint16_t               band;
	uint16_t               dur_s;
	uint8_t                ret_subtype;
	uint32_t               ret_addr;
	bool                   sd_mounted;
	bool                   armed;
} wt_ctx_t;

bool watcher_trial_preflight(wt_ctx_t *ctx);
bool watcher_trial_deadline_reached(const wt_ctx_t *ctx);
bool watcher_trial_save_sd(wt_ctx_t *ctx, const char *app_name,
			   const char *tag, const char *full_json);
void watcher_trial_finish(wt_ctx_t *ctx, const char *app_name,
			  const char *tag, const char *full_json,
			  const char *summary_json);

#endif /* SDR_BOARD_WATCHER */

#endif /* WATCHER_TRIAL_H_ */
