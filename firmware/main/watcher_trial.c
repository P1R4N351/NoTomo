/* SPDX-License-Identifier: AGPL-3.0-or-later */
/* SenseCAP Watcher ota_2 fail-closed trial-slot runtime (seq=148).
 * - Never calls nvs_flash_erase().
 * - Never calls esp_ota_mark_app_valid_cancel_rollback().
 * - Validates running ota_2 @ 0x1E00000 and return ota_0/ota_1 "xiaozhi" descriptor.
 * - Arms return boot partition BEFORE touching RF or SD hardware.
 * - NASA Power-of-Ten compliant (<= 60 lines/fn, zero while). */
#include "watcher_trial.h"

#if defined(SDR_BOARD_WATCHER) && SDR_BOARD_WATCHER

#include <inttypes.h>
#include <stdio.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

#include "driver/gpio.h"
#include "driver/i2c_master.h"
#include "driver/sdspi_host.h"
#include "driver/spi_common.h"
#include "esp_app_desc.h"
#include "esp_ota_ops.h"
#include "esp_system.h"
#include "esp_vfs_fat.h"
#include "freertos/FreeRTOS.h"
#include "freertos/task.h"
#include "nvs.h"
#include "nvs_flash.h"
#include "sdmmc_cmd.h"

#define W_I2C_SDA       GPIO_NUM_47
#define W_I2C_SCL       GPIO_NUM_48
#define W_SPI2_SCLK     GPIO_NUM_4
#define W_SPI2_MOSI     GPIO_NUM_5
#define W_SPI2_MISO     GPIO_NUM_6
#define W_WE2_CS        GPIO_NUM_21
#define W_SD_CS         GPIO_NUM_46

#define WT_SD_MOUNT     "/sdcard"
#define WT_SD_ROOT      "/sdcard/piranesi"
#define WT_SD_DIR       "/sdcard/piranesi/sdr"
#define WT_SD_MANIFEST  "/sdcard/piranesi/sdr/manifest.ndjson"

static const char k_trial_canary[] __attribute__((used)) = WT_CANARY;
static sdmmc_card_t *g_sd_card;
static bool g_spi2_inited;

static void write_last_json_nvs(const char *json)
{
	if (!json) return;
	char clipped[WT_LAST_JSON_MAX];
	(void)snprintf(clipped, sizeof(clipped), "%s", json);
	nvs_handle_t h = 0;
	if (nvs_open(WT_SWAP_NS, NVS_READWRITE, &h) == ESP_OK) {
		(void)nvs_set_str(h, WT_KEY_LAST_JSON, clipped);
		(void)nvs_commit(h);
		nvs_close(h);
	}
}

static void fail_closed_halt(const char *reason)
{
	printf("[TRIAL] FAIL_CLOSED_HALT reason=%s (RF off, otadata preserved)\n",
	       reason ? reason : "unknown");
	(void)fflush(stdout);
}

static void fail_closed_rollback(const char *reason)
{
	const esp_partition_t *run = esp_ota_get_running_partition();
	const esp_partition_t *boot = esp_ota_get_boot_partition();
	if (!run || !boot ||
	    !wt_can_mark_invalid((uint8_t)run->subtype, (uint32_t)run->address,
				 (uint8_t)boot->subtype, (uint32_t)boot->address)) {
		fail_closed_halt(reason);
		return;
	}
	printf("[TRIAL] FAIL_CLOSED_ROLLBACK reason=%s\n", reason ? reason : "unknown");
	(void)fflush(stdout);
	(void)esp_ota_mark_app_invalid_rollback_and_reboot();
}

static bool tca_read16(i2c_master_dev_handle_t dev, uint8_t reg, uint16_t *out)
{
	uint8_t rx[2] = { 0 };
	if (i2c_master_transmit_receive(dev, &reg, 1U, rx, 2U, 200) != ESP_OK) return false;
	*out = (uint16_t)rx[0] | (uint16_t)((uint16_t)rx[1] << 8);
	return true;
}

static bool tca_write16(i2c_master_dev_handle_t dev, uint8_t reg, uint16_t val)
{
	uint8_t tx[3] = { reg, (uint8_t)(val & 0xFFU), (uint8_t)((val >> 8) & 0xFFU) };
	return i2c_master_transmit(dev, tx, 3U, 200) == ESP_OK;
}

static bool watcher_power_sd_latch(bool *det_inserted)
{
	i2c_master_bus_config_t bcfg = {
		.i2c_port = I2C_NUM_0,
		.sda_io_num = W_I2C_SDA,
		.scl_io_num = W_I2C_SCL,
		.clk_source = I2C_CLK_SRC_DEFAULT,
		.glitch_ignore_cnt = 7,
		.flags = { .enable_internal_pullup = 1 },
	};
	i2c_master_bus_handle_t bus = NULL;
	if (i2c_new_master_bus(&bcfg, &bus) != ESP_OK) return false;
	i2c_device_config_t dcfg = {
		.dev_addr_length = I2C_ADDR_BIT_LEN_7,
		.device_address = WT_TCA9555_ADDR,
		.scl_speed_hz = 400000,
	};
	i2c_master_dev_handle_t dev = NULL;
	bool ok = (i2c_master_bus_add_device(bus, &dcfg, &dev) == ESP_OK);
	uint16_t cur_out = 0U, cur_dir = 0U, in_reg = 0xFFFFU;
	uint16_t new_out = 0U, new_dir = 0U;
	if (ok) {
		ok = tca_read16(dev, WT_TCA9555_REG_OUTPUT, &cur_out) &&
		     tca_read16(dev, WT_TCA9555_REG_DIR, &cur_dir);
	}
	if (ok) {
		wt_tca9555_latch_plan(cur_out, cur_dir, &new_out, &new_dir);
		/* Write OUTPUT before DIR so BSP_PWR_SYSTEM never dips LOW. */
		ok = tca_write16(dev, WT_TCA9555_REG_OUTPUT, new_out) &&
		     tca_write16(dev, WT_TCA9555_REG_DIR, new_dir);
	}
	if (ok && tca_read16(dev, WT_TCA9555_REG_INPUT, &in_reg) && det_inserted) {
		*det_inserted = ((in_reg & WT_EXP_BIT_SD_DET) == 0U);
	}
	if (dev) (void)i2c_master_bus_rm_device(dev);
	(void)i2c_del_master_bus(bus);
	return ok;
}

static bool park_we2_and_init_spi2(void)
{
	gpio_config_t we2 = {
		.pin_bit_mask = (1ULL << W_WE2_CS),
		.mode = GPIO_MODE_OUTPUT,
		.pull_up_en = GPIO_PULLUP_ENABLE,
		.pull_down_en = GPIO_PULLDOWN_DISABLE,
		.intr_type = GPIO_INTR_DISABLE,
	};
	if (gpio_config(&we2) != ESP_OK || gpio_set_level(W_WE2_CS, 1) != ESP_OK) return false;
	(void)gpio_set_pull_mode(W_SPI2_MISO, GPIO_PULLUP_ONLY);
	if (g_spi2_inited) return true;
	spi_bus_config_t scfg = {
		.mosi_io_num = W_SPI2_MOSI,
		.miso_io_num = W_SPI2_MISO,
		.sclk_io_num = W_SPI2_SCLK,
		.quadwp_io_num = -1,
		.quadhd_io_num = -1,
		.max_transfer_sz = 4095,
	};
	if (spi_bus_initialize(SPI2_HOST, &scfg, SPI_DMA_CH_AUTO) != ESP_OK) return false;
	g_spi2_inited = true;
	return true;
}

static bool ensure_dir(const char *path)
{
	struct stat st = { 0 };
	if (stat(path, &st) == 0) return S_ISDIR(st.st_mode);
	return mkdir(path, 0755) == 0;
}

static bool sd_mount_watcher(void)
{
	bool det = true;
	if (!watcher_power_sd_latch(&det) || !det || !park_we2_and_init_spi2()) return false;
	sdmmc_host_t host = SDSPI_HOST_DEFAULT();
	host.slot = SPI2_HOST;
	host.max_freq_khz = 10000;
	sdspi_device_config_t slot = SDSPI_DEVICE_CONFIG_DEFAULT();
	slot.gpio_cs = W_SD_CS;
	slot.host_id = SPI2_HOST;
	esp_vfs_fat_sdmmc_mount_config_t mcfg = {
		.format_if_mount_failed = false,
		.max_files = 4,
		.allocation_unit_size = 0,
	};
	esp_err_t err = ESP_FAIL;
	for (int att = 0; att < 3 && err != ESP_OK; att++) {
		if (att > 0) vTaskDelay(pdMS_TO_TICKS(300));
		err = esp_vfs_fat_sdspi_mount(WT_SD_MOUNT, &host, &slot, &mcfg, &g_sd_card);
	}
	if (err != ESP_OK) return false;
	(void)ensure_dir(WT_SD_ROOT);
	(void)ensure_dir(WT_SD_DIR);
	return true;
}

static void sd_unmount_watcher(wt_ctx_t *ctx)
{
	if (!ctx || !ctx->sd_mounted) return;
	(void)esp_vfs_fat_sdcard_unmount(WT_SD_MOUNT, g_sd_card);
	g_sd_card = NULL;
	ctx->sd_mounted = false;
	if (g_spi2_inited) {
		(void)spi_bus_free(SPI2_HOST);
		g_spi2_inited = false;
	}
}

static void hard_timer_cb(void *arg)
{
	(void)arg;
	/* Never touch FATFS/SD, NVS, or otadata from timer context.
	 * job_magic was cleared and ret_part committed to otadata before RF init. */
	printf("[TRIAL] HARD_TIMER -> rebooting\n");
	(void)fflush(stdout);
	esp_restart();
}

static bool arm_hard_timer(wt_ctx_t *ctx, uint32_t timeout_s)
{
	if (!ctx || timeout_s == 0U) return false;
	const esp_timer_create_args_t args = {
		.callback = hard_timer_cb,
		.name = "wt_hard_wd",
	};
	if (esp_timer_create(&args, &ctx->wd_timer) != ESP_OK || !ctx->wd_timer) {
		return false;
	}
	if (esp_timer_start_once(ctx->wd_timer, (uint64_t)timeout_s * 1000000ULL) != ESP_OK) {
		(void)esp_timer_delete(ctx->wd_timer);
		ctx->wd_timer = NULL;
		return false;
	}
	return true;
}

static bool read_and_disarm_job(wt_ctx_t *ctx, uint32_t *magic_out)
{
	nvs_handle_t h = 0;
	if (nvs_open(WT_SWAP_NS, NVS_READWRITE, &h) != ESP_OK) return false;
	uint32_t magic = 0U, seq = 0U, ret_addr = 0U;
	uint16_t dur_s = 0U, band = 0U;
	uint8_t mode = 0U, ret_sub = 0U;
	const esp_err_t r_magic = nvs_get_u32(h, WT_KEY_MAGIC, &magic);
	const esp_err_t r_seq   = nvs_get_u32(h, WT_KEY_SEQ, &seq);
	const esp_err_t r_mode  = nvs_get_u8(h, WT_KEY_MODE, &mode);
	const esp_err_t r_dur   = nvs_get_u16(h, WT_KEY_DUR_S, &dur_s);
	const esp_err_t r_band  = nvs_get_u16(h, WT_KEY_BAND, &band);
	const esp_err_t r_rsub  = nvs_get_u8(h, WT_KEY_RET_SUBTYPE, &ret_sub);
	const esp_err_t r_raddr = nvs_get_u32(h, WT_KEY_RET_ADDR, &ret_addr);
	bool disarm_ok = true;
	if (r_magic == ESP_OK && magic == WT_JOB_MAGIC) {
		const esp_err_t e1 = nvs_set_u32(h, WT_KEY_MAGIC, 0U);
		const esp_err_t e2 = (e1 == ESP_OK) ? nvs_commit(h) : e1;
		disarm_ok = (e2 == ESP_OK);
	}
	nvs_close(h);
	const bool reads_ok = (r_magic == ESP_OK && r_seq == ESP_OK && r_mode == ESP_OK &&
			       r_dur == ESP_OK && r_band == ESP_OK &&
			       r_rsub == ESP_OK && r_raddr == ESP_OK);
	if (!reads_ok || !disarm_ok || !wt_validate_seq(seq)) return false;
	*magic_out = magic;
	ctx->seq = seq;
	ctx->mode = mode;
	ctx->band = band;
	ctx->dur_s = wt_clamp_dur_s(dur_s);
	ctx->ret_subtype = ret_sub;
	ctx->ret_addr = ret_addr;
	return true;
}

bool watcher_trial_preflight(wt_ctx_t *ctx)
{
	if (!ctx) { fail_closed_halt("null_ctx"); return false; }
	memset(ctx, 0, sizeof(*ctx));
	(void)k_trial_canary;
	printf("[TRIAL] guard=%.34s\n", k_trial_canary);
	const esp_partition_t *run = esp_ota_get_running_partition();
	if (!run || !wt_validate_running_slot((uint8_t)run->subtype, (uint32_t)run->address)) {
		fail_closed_halt("not_ota2"); return false;
	}
	if (nvs_flash_init() != ESP_OK) { fail_closed_rollback("nvs_init"); return false; }
	uint32_t magic = 0U;
	if (!read_and_disarm_job(ctx, &magic)) { fail_closed_rollback("nvs_disarm"); return false; }
	const esp_partition_t *ret_p = esp_partition_find_first(
		ESP_PARTITION_TYPE_APP, (esp_partition_subtype_t)ctx->ret_subtype, NULL);
	if (!ret_p || ret_p == run) { fail_closed_rollback("bad_ret_part"); return false; }
	esp_app_desc_t desc;
	memset(&desc, 0, sizeof(desc));
	if (esp_ota_get_partition_description(ret_p, &desc) != ESP_OK) {
		fail_closed_rollback("ret_desc_read"); return false;
	}
	if (!wt_validate_return_slot(magic, ctx->ret_subtype, ctx->ret_addr,
				     (uint32_t)ret_p->address, desc.project_name)) {
		fail_closed_rollback("invalid_job_or_os"); return false;
	}
	if (esp_ota_set_boot_partition(ret_p) != ESP_OK) {
		fail_closed_halt("set_boot_failed"); return false;
	}
	ctx->ret_part = ret_p;
	ctx->t_start_us = esp_timer_get_time();
	ctx->deadline_us = ctx->t_start_us + (int64_t)ctx->dur_s * 1000000LL;
	if (!arm_hard_timer(ctx, (uint32_t)ctx->dur_s + 20U)) {
		printf("[TRIAL] FAIL_CLOSED reason=wd_arm -> restarting to armed OS\n");
		(void)fflush(stdout);
		esp_restart();
		return false;
	}
	ctx->armed = true;
	ctx->sd_mounted = sd_mount_watcher();
	printf("[TRIAL] armed return=%s(0x%06" PRIx32 ") seq=%" PRIu32 " dur=%us sd=%d\n",
	       ret_p->label, (uint32_t)ret_p->address, ctx->seq,
	       (unsigned)ctx->dur_s, ctx->sd_mounted ? 1 : 0);
	return true;
}

bool watcher_trial_deadline_reached(const wt_ctx_t *ctx)
{
	if (!ctx || !ctx->armed) return true;
	return esp_timer_get_time() >= ctx->deadline_us;
}

bool watcher_trial_save_sd(wt_ctx_t *ctx, const char *app_name,
			   const char *tag, const char *full_json)
{
	if (!ctx || !ctx->sd_mounted || !full_json || !tag) return false;
	char fname[64], tmp_path[80], dst_path[96];
	(void)snprintf(fname, sizeof(fname), "seq_%05" PRIu32 "_%s.json", ctx->seq, tag);
	(void)snprintf(tmp_path, sizeof(tmp_path), "%s/_write.tmp", WT_SD_DIR);
	(void)snprintf(dst_path, sizeof(dst_path), "%s/%s", WT_SD_DIR, fname);
	FILE *fp = fopen(tmp_path, "wb");
	if (!fp) return false;
	const size_t len = strlen(full_json);
	const size_t wr = fwrite(full_json, 1U, len, fp);
	const bool nl_ok = (len > 0U && full_json[len - 1U] == '\n') || (fputc('\n', fp) == '\n');
	bool ok = (wr == len && nl_ok && fflush(fp) == 0 && fsync(fileno(fp)) == 0);
	if (fclose(fp) != 0) ok = false;
	if (!ok) { (void)unlink(tmp_path); return false; }
	(void)unlink(dst_path);
	if (rename(tmp_path, dst_path) != 0) { (void)unlink(tmp_path); return false; }
	const uint32_t ms = (uint32_t)((esp_timer_get_time() - ctx->t_start_us) / 1000LL);
	FILE *mf = fopen(WT_SD_MANIFEST, "ab");
	if (mf) {
		fprintf(mf, "{\"seq\":%" PRIu32 ",\"app\":\"%s\",\"file\":\"%s\",\"bytes\":%lu,\"ms\":%" PRIu32 "}\n",
			ctx->seq, app_name ? app_name : "unknown", fname, (unsigned long)len, ms);
		(void)fflush(mf);
		(void)fsync(fileno(mf));
		(void)fclose(mf);
	}
	printf("[TRIAL] SD saved %s (%lu B)\n", dst_path, (unsigned long)len);
	return true;
}

void watcher_trial_finish(wt_ctx_t *ctx, const char *app_name,
			  const char *tag, const char *full_json,
			  const char *summary_json)
{
	if (!ctx) return;
	if (full_json && ctx->sd_mounted) {
		(void)watcher_trial_save_sd(ctx, app_name, tag, full_json);
	}
	if (summary_json) write_last_json_nvs(summary_json);
	if (ctx->wd_timer) {
		(void)esp_timer_stop(ctx->wd_timer);
		(void)esp_timer_delete(ctx->wd_timer);
		ctx->wd_timer = NULL;
	}
	sd_unmount_watcher(ctx);
	/* Return OS slot was already committed to otadata in preflight; never rewrite it. */
	printf("[TRIAL] DONE -> rebooting to %s\n", ctx->ret_part ? ctx->ret_part->label : "?");
	(void)fflush(stdout);
	vTaskDelay(pdMS_TO_TICKS(150));
	esp_restart();
}

#endif /* SDR_BOARD_WATCHER */
