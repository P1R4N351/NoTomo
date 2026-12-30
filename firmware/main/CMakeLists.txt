idf_component_register(
    SRCS "app_main.c"
         "../../src/notomo_ta_anchor.c"
         "../../src/softsim_gate.c"
         "watcher_trial.c"
         "../../src/novsa_dsp.c"
         "../../src/novsa_sync.c"
         "../../src/noscatter_phy.c"
         "../../src/noscatter_dd.c"
         "../../src/noscatter_sr.c"
         "../../src/notomo_calib.c"
         "../../src/notomo_synth.c"
         "../../src/notomo_bistatic.c"
         "../../src/notomo_json.c"
    INCLUDE_DIRS "." "../../include"
    REQUIRES esp_sdr nvs_flash app_update esp_partition esp_timer
             esp_driver_gpio esp_driver_spi esp_driver_i2c
             esp_driver_sdspi sdmmc fatfs esp_app_format
)
target_compile_options(${COMPONENT_LIB} PRIVATE -Wall -Wextra -Werror)
