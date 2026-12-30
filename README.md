# NoTomo

Receive-only multi-band coherent-aperture cellular tomograph, GTD diffraction-exponent (`γ`) classifier, carrier-normalized bistatic velocity spur filter, and 2D ellipsoid backprojector for bare `ESP32-S3` (`M5StickS3` and `SenseCAP Watcher ota_2`).

**Status:** `v1.0.0` — live hardware-accepted on SenseCAP Watcher `ota_2` (`PCI 156`, 4 bands, `712.50 MHz` center span, `analyze_ms=3216.67 ms`, zero WDT/panic, clean auto-return to `ota_1`).

## Capabilities

- **Wide-Range XO Acquisition & Carryover (`firmware/main/app_main.c`):** Sweeps coarse `base_ppb` offsets (`{seed_ppb, -6000, 0, -12000, 6000, 12000}`) across the `±12.75 kHz` baseband PSS search window and carries locked crystal correction between bands so warmed `ESP32-S3` crystals (`-7.9 .. -8.0 ppm`) lock 4/4 bands reliably.
- **Hardware-FPU 32-Tone Re-Anchored Phasor Correlation (`src/notomo_trig.h`):** Runs steady-state inner CRS tone loops in 32-bit hardware `float` (`mul.s`/`madd.s`/`msub.s`) with 32-tone re-anchored phasor stepping and LTE DC-gap detection, reducing full 4-band on-chip analysis from `> 30,000 ms` (WDT) to `3,216.67 ms` at 240 MHz.
- **Derivative-Augmented Taylor-3col LOS Anchor (`src/notomo_calib.c`):** Removes random per-band retune LO phase, scalar RF gain, and baseband FFT trigger slope across non-contiguous bands of a common `PCI`, using a conditioned 3-column Gram model (`det >= 0.08`, `dt >= 20 ns`).
- **Sub-Aperture-Conditioned Real-GTD LOBO Coherence Gate (`src/notomo_calib.c`):** Predicts each held-out band from the remaining $B-1$ bands via a closed-form $4 \times 4$ real-GTD normal system weighted by training sub-aperture fill; switches automatically between `COHERENT_APERTURE` (`η_coh ≥ 0.45`) and `GROUP_PHASE_FREE` (`η_coh < 0.45`) when commercial RRU TX phases are uncalibrated.
- **Joint Multi-Band Sparse RELAX & GTD Classifier (`src/notomo_synth.c`):** Classifies `EDGE_DIFFRACTION` (`γ < -0.25`), `SPECULAR_WALL` (`|γ| ≤ 0.25`), `CURVED_SURFACE` (`0.25 < γ ≤ 0.75`), and `CORNER_TRIHEDRAL` (`γ > 0.75`) across `712.5 MHz` span (`55.56 ns` single-band vs `1.369 ns` virtual Rayleigh width).
- **Carrier-Normalized Velocity Spur Filter & 2D Bistatic Grid (`src/notomo_bistatic.c`):** Rejects constant-Hz EMI/oscillator spurs across bands while verifying physical range-rate targets ($v_b = -c\,\nu_b / f_b$), and evaluates exact `25 × 25` prolate ellipsoid / far-field paraboloid excess-delay occupancy grids.

## Live Hardware Acceptance (`SenseCAP Watcher ota_2`, `2026-12-30T07:01Z`)

Captured on-chip (`data/notomo_v1.0.0_watcher_zlab.json`, SD payload `9,704 B`, SHA-256 `seq=59`):

| Band (MHz) | PRB | Duplex | Gain | Locked XO `ppb` | Valid Frames | SINR (dB) | Single-Band Taps |
| --- | ---: | :---: | ---: | ---: | ---: | ---: | ---: |
| `2120.0` | 100 | FDD | 52 | `-7905` | 244 / 256 | `12.25` | 4 |
| `1937.5` | 75 | FDD | 52 | `-7922` | 250 / 256 | `13.67` | 5 |
| `2605.0` | 100 | TDD | 52 | `-7990` | 250 / 256 | `18.99` | 4 |
| `2650.0` | 100 | FDD | 48 | `-8044` | 248 / 256 | `17.10` | 2 |

- **Empirical Coherence Gate Result (Candid Null for Coherent Synthesis):** `eta_coh = 0.0075` (`< 0.45`), `coherent_locked = false`, automatically selecting `GROUP_PHASE_FREE` across the commercial 4-band `PCI 156` deployment (`712.50 MHz` span).
- **On-Chip Runtime:** `analyze_ms = 3216.67 ms` (`0` task WDT / panic / Guru events; clean auto-return to `ota_1`, `cb_tripped = false`).
- **Group-Phase-Free Synthesis Taps (`6`):** `3.370 ns` (`1.010 m`, `-12.14 dB`, `EDGE_DIFFRACTION`), `52.320 ns` (`15.680 m`, `-13.05 dB`, `SPECULAR_WALL`), `189.660 ns` (`56.842 m`, `-26.41 dB`, `g=-2.000`, `r2=0.807`, `EDGE_DIFFRACTION`), `3.000 ns` (`0.899 m`, `-27.91 dB`), `95.200 ns` (`28.532 m`, `-26.65 dB`, `CORNER_TRIHEDRAL`, `r2=0.529`), `42.110 ns` (`12.620 m`, `-33.08 dB`).
- **Multi-Band Tap Clusters (`7`):** strongest 2-band consensus cluster `44.78 ± 4.02 ns` (`13.42 m`, `-13.68 dB`, `CORNER_TRIHEDRAL`); `159.39 ns` (`47.77 m`, `-22.82 dB`) aligns with prior static Z-Lab scatterer (`155.69 ns`).
- **Stationary Empty-Room Velocity Check (`2` pairs):** `151.91 ns` (`0.0217 ± 0.0907 m/s`, `raw_hz_span=0.488 Hz`, `velocity_verified=false`, `is_fixed_hz_spur=false`) and `217.01 ns` (`0.0046 ± 0.0709 m/s`, `raw_hz_span=0.098 Hz`, `velocity_verified=false`, `is_fixed_hz_spur=false`).
- **2D Bistatic Ellipsoid Grid:** peak `(0.00, 33.33) m`, dynamic range `11.68 dB`.

## Verification Summary (`v1.0.0`)

```sh
make check   # P10 check, nm .data/.bss=0, C11 contract suite, independent Python ref tests, ASan/UBSan
```

- **NASA Power-of-Ten & Memory:** `4` core `notomo_*.c` files, `43` functions, `max_span=55` (`<= 60`), `0` violations, `0` `while`/`goto`/heap in DSP core, `STATIC_DATA_BSS_COUNT 0`.
- **Host & Independent Python Reference Suite (`make check`):**
  - `contract_test` & `contract_test_asan` (ASan/UBSan): **PASS**
  - `TEST 1` (`coherent-sim`, 2-tap GTD `32.0 / 36.5 ns`, `γ=-0.5 / +1.0`): **PASS** — `eta_coh=0.9248`, `tap1=32.00 ns (g=-0.51 EDGE_DIFFRACTION)`, `tap2=36.54 ns (g=0.90 CORNER_TRIHEDRAL)`
  - `TEST 2` (`incoherent-gate`, random RRU phases): **PASS** — `eta_coh=0.0000` -> `GROUP_PHASE_FREE`, peak `34.03 ns`
  - `TEST 3` (`spur-filter`): **PASS** — walker `1.400 m/s (verified=True)`; fixed `12.50 Hz` spur `raw_hz_span=0.000 Hz (is_fixed_hz_spur=True)`
  - `TEST 4` (2D bistatic locus): **PASS** — ellipsoid `peak=(-20.0, 55.0) m, dr=47.29 m (exp 46.65 m), DR=22.1 dB`; paraboloid `peak=(55.0, -40.0) m, dr=30.01 m (exp 30.00 m), DR=20.7 dB`
  - `TEST 5` (empirical Z-Lab `PCI 156` replay): **PASS** — `span=712.5 MHz`, cluster `155.69 ± 0.31 ns (46.66 m, gamma=2.00 CORNER_TRIHEDRAL), DR=13.1 dB`
  - `TEST 6` (RFC-8259 non-finite JSON): **PASS** — `NaN`/`±Inf` emitted as `null`
- **Dual-Board `ESP-IDF v6.1.1` Receive-Only Release Binaries:**
  - `notomo-v1.0.0-m5sticks3.bin`: `350,288 B`, SHA-256 `36f9a1d5119dc58224488a5fd56ccb1b3a59f8f254daa34eeba692d8c12f43eb`
  - `notomo-v1.0.0-watcher-ota2.bin`: `503,984 B` (`< 2,097,152 B`, `76%` free), SHA-256 `d92b97201c28d6fc17549025b7e653a17a00b383b4c3598a33422638418a3d49`, `0` TX/DAC/Wi-Fi symbols, `magic=0xabcd5432`, `proj=noscatter_fw`, `ver=1.0.0`, canary `PIRANESI_TRIAL_SLOT_AUTO_RETURN_V2`, `partition-table.bin` SHA-256 `23e225124279140d4ec3e87c549e671ef62b9df610df454dcce4438c2cfdefdd`.
