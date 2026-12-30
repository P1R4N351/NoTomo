# NoTomo

Receive-only multi-band coherent-aperture cellular tomograph, GTD diffraction-exponent (`γ`) classifier, carrier-normalized bistatic velocity spur filter, and 2D ellipsoid backprojector for bare `ESP32-S3` (`M5StickS3` and `SenseCAP Watcher ota_2`).

**Status:** `v0.1.0` offline host-verified & dual-board `ESP-IDF v6.1.1` build-verified baseline (local repository only — no remote or push before live Watcher `ota_2` acceptance run).

## Capabilities

- **Derivative-Augmented Taylor-3col LOS Anchor (`src/notomo_calib.c`):** Removes random per-band retune LO phase $\theta_{\text{LO},b}$, scalar RF gain $G_b$, and baseband FFT trigger slope $t_{\text{win},b}$ from complex CRS channel estimates across non-contiguous bands of a common `PCI`, using a conditioned 3-column Gram model (`det >= 0.08`, `dt >= 20 ns`) to eliminate sub-Rayleigh multipath pull on the LOS anchor.
- **Sub-Aperture-Conditioned Real-GTD LOBO Coherence Gate (`src/notomo_calib.c`):** Predicts each held-out band from the other $B-1$ bands via a closed-form $4 \times 4$ real-GTD normal system weighted by training sub-aperture fill; switches automatically between `COHERENT_APERTURE` (`η_coh ≥ 0.45`) and `GROUP_PHASE_FREE` (`η_coh < 0.45`) when RRU TX phases are uncalibrated.
- **Joint Multi-Band Sparse RELAX & GTD Classifier (`src/notomo_synth.c`):** Resolves sub-Rayleigh scatterers across `712.5 MHz` center span (`1937.5`–`2650.0 MHz`, `55.56 ns` single-band vs `1.369 ns` virtual Rayleigh width), running 6 delay-update cycles followed by 18 fixed-delay GTD refinement cycles to classify `EDGE_DIFFRACTION` (`γ < -0.25`), `SPECULAR_WALL` (`|γ| ≤ 0.25`), `CURVED_SURFACE` (`0.25 < γ ≤ 0.75`), and `CORNER_TRIHEDRAL` (`γ > 0.75`).
- **Carrier-Normalized Velocity Spur Filter & 2D Bistatic Grid (`src/notomo_bistatic.c`):** Rejects constant-Hz EMI/oscillator spurs across bands while verifying physical range-rate targets ($v_b = -c\,\nu_b / f_b$), and evaluates exact `25 × 25` prolate ellipsoid / far-field paraboloid excess-delay occupancy grids.
- **Empirical Z-Lab `PCI 156` Replay (`data/zlab_pci156_seq00053.json`):** Verified against real 4-band Z-Lab captures (`1937.5`, `2120.0`, `2605.0`, `2650.0 MHz`; `712.5 MHz` center span).

## Verification Summary (`v0.1.0`)

```sh
make check   # P10 check, nm .data/.bss=0, C11 contract suite, independent Python ref tests, ASan/UBSan
```

- **NASA Power-of-Ten & Memory:** `4` core `notomo_*.c` files, `40` functions, `max_span=54` (`<= 60`), `0` violations, `0` `while`/`goto`/heap in DSP core, `STATIC_DATA_BSS_COUNT 0`. (`firmware/main/app_main.c`: `5` functions, `max_span=53`; init-time PSRAM `heap_caps_calloc` only.)
- **Host & Independent Python Reference Suite (`make check`):**
  - `contract_test` & `contract_test_asan` (ASan/UBSan): **PASS**
  - `TEST 1` (`coherent-sim`, 2-tap GTD `32.0 / 36.5 ns`, `γ=-0.5 / +1.0`): **PASS** — `eta_coh=0.9378`, `tap1=32.00 ns (g=-0.55 EDGE_DIFFRACTION)`, `tap2=36.54 ns (g=0.96 CORNER_TRIHEDRAL)`
  - `TEST 2` (`incoherent-gate`, random RRU phases): **PASS** — `eta_coh=0.0000` -> `GROUP_PHASE_FREE`, peak `34.01 ns`
  - `TEST 3` (`spur-filter`): **PASS** — walker `1.400 m/s (verified=True)`; fixed `12.50 Hz` spur `raw_hz_span=0.000 Hz (is_fixed_hz_spur=True)`
  - `TEST 4` (2D bistatic locus): **PASS** — ellipsoid `peak=(-20.0, 55.0) m, dr=47.29 m (exp 46.65 m), DR=22.1 dB`; paraboloid `peak=(55.0, -40.0) m, dr=30.01 m (exp 30.00 m), DR=20.7 dB`
  - `TEST 5` (empirical Z-Lab `PCI 156` replay): **PASS** — `span=712.5 MHz`, cluster `155.69 ± 0.31 ns (46.66 m, gamma=2.00 CORNER_TRIHEDRAL), DR=13.1 dB`
  - `TEST 6` (RFC-8259 non-finite JSON): **PASS** — `NaN`/`±Inf` emitted as `null`
- **Delta #27 Fault-Injection Validation:**
  - Disable LOS trigger-delay derotation (`src/notomo_calib.c`): caught (`rc=2`)
  - Disable fixed-Hz spur flag (`src/notomo_bistatic.c`): caught (`rc=2`, `TEST 3`)
- **Dual-Board `ESP-IDF v6.1.1` Receive-Only Firmware:**
  - `m5sticks3`: `319,136 B` (`< 2,097,152 B`), SHA-256 `662b917ccc0ea18818520b26096c153c89b12236a19f27507cbc1b9af69721c5`, `0` `esp_sdr_tx_*`/`esp_sdr_dac_*` symbols, `magic=0xabcd5432`, `proj=notomo_fw`, `ver=0.1.0`, `idf=v6.1.1`
  - `sensecap-watcher ota_2`: `471,584 B` (`< 2,097,152 B`, `77.5%` free), SHA-256 `8e065f9ebc92908efdb2a048892e7cfc7a596c76c8821ed28c84e2695c31c9be`, `0` `esp_sdr_tx_*`/`esp_sdr_dac_*` symbols, `partition-table.bin` SHA-256 `23e225124279140d4ec3e87c549e671ef62b9df610df454dcce4438c2cfdefdd`, `app_main` calls `watcher_trial_preflight` (`0x4200fa2a`) before `esp_sdr_init` (`0x4200fa33`).
