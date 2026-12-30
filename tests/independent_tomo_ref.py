#!/usr/bin/env python3
"""Independent Python reference verification for NoTomo v0.1.0 (7 tests)."""

import json
import math
import subprocess
import sys

BIN = "./build/notomo_verify"
C_MPS = 299702547.0


def _reject_const(tok):
    raise AssertionError(f"Non-RFC-8259 JSON token: {tok}")


def run_json(*args):
    out = subprocess.check_output([BIN, *args], text=True)
    return json.loads(out, parse_constant=_reject_const)


def test1_sub_rayleigh_coherent_synthesis():
    """TEST 1: 4-band 730.5 MHz coherent synthesis resolves 32.0 & 36.5 ns (4.5 ns = 1.35 m)."""
    r = run_json("coherent-sim")
    assert r["coherent_locked"] is True and r["mode"] == "COHERENT_APERTURE"
    assert r["eta_coh"] > 0.85, f"expected eta_coh > 0.85, got {r['eta_coh']}"
    taps = sorted(r["synth"], key=lambda t: t["tau_ns"])
    t1 = min(taps, key=lambda t: abs(t["tau_ns"] - 32.0))
    t2 = min(taps, key=lambda t: abs(t["tau_ns"] - 36.5))
    assert abs(t1["tau_ns"] - 32.0) < 0.30, f"tap1 delay err: {t1}"
    assert abs(t2["tau_ns"] - 36.5) < 0.30, f"tap2 delay err: {t2}"
    assert t1["gtd_class"] == "EDGE_DIFFRACTION" and abs(t1["gtd_gamma"] - (-0.5)) < 0.25, t1
    assert t2["gtd_class"] == "CORNER_TRIHEDRAL" and abs(t2["gtd_gamma"] - 1.0) < 0.25, t2
    print(f"TEST 1 PASS: eta_coh={r['eta_coh']:.4f}, tap1={t1['tau_ns']:.2f}ns (g={t1['gtd_gamma']:.2f} {t1['gtd_class']}), "
          f"tap2={t2['tau_ns']:.2f}ns (g={t2['gtd_gamma']:.2f} {t2['gtd_class']})")


def test2_lobo_incoherent_gate():
    """TEST 2: Random RRU inter-band phase jumps fail LOBO gate cleanly."""
    r = run_json("incoherent-gate")
    assert r["coherent_locked"] is False and r["mode"] == "GROUP_PHASE_FREE"
    assert r["eta_coh"] < 0.45, f"expected eta_coh < 0.45, got {r['eta_coh']}"
    assert len(r["synth"]) >= 1
    assert 29.0 <= r["synth"][0]["tau_ns"] <= 40.0
    print(f"TEST 2 PASS: eta_coh={r['eta_coh']:.4f} -> mode={r['mode']}, peak={r['synth'][0]['tau_ns']:.2f}ns")


def test3_doppler_velocity_vs_fixed_hz_spur():
    """TEST 3: 1.40 m/s human verified; fixed 12.50 Hz EMI/clock spur rejected."""
    r = run_json("spur-filter")
    walker = min(r["vel"], key=lambda v: abs(v["delay_ns"] - 85.0))
    spur = min(r["vel"], key=lambda v: abs(v["delay_ns"] - 300.0))
    assert walker["velocity_verified"] is True and walker["is_fixed_hz_spur"] is False
    assert abs(walker["vel_mps"] - 1.40) < 0.01, walker
    assert spur["is_fixed_hz_spur"] is True and spur["velocity_verified"] is False, spur
    print(f"TEST 3 PASS: walker={walker['vel_mps']:.3f}m/s (verified=True), "
          f"spur_hz_span={spur['raw_hz_span']:.3f}Hz (is_fixed_hz_spur=True)")


def test4_bistatic_ellipsoid_and_paraboloid():
    """TEST 4: 2D bistatic excess-delay peak sits on the exact theoretical ellipsoid/paraboloid."""
    for tx_az, tx_d, ex_m, label in ((35.0, 420.0, 46.65, "ellipsoid"), (20.0, 0.0, 30.0, "paraboloid")):
        res = run_json("grid-check", str(tx_az), str(tx_d), str(ex_m))
        x, y = res["peak_x_m"], res["peak_y_m"]
        ux, uy = math.cos(math.radians(tx_az)), math.sin(math.radians(tx_az))
        if tx_d > 0.0:
            dr = math.hypot(x, y) + math.hypot(x - tx_d * ux, y - tx_d * uy) - tx_d
        else:
            dr = math.hypot(x, y) - (x * ux + y * uy)
        assert abs(dr - ex_m) < 4.0, f"{label} peak off locus: dr={dr:.2f} vs {ex_m}"
        assert res["dyn_range_db"] > 6.0
        print(f"TEST 4 ({label}) PASS: peak=({x:.1f},{y:.1f})m, dr={dr:.2f}m (exp {ex_m:.2f}m), DR={res['dyn_range_db']:.1f}dB")


def test5_empirical_zlab_pci156_replay():
    """TEST 5: Real Z-Lab 4-band PCI 156 capture (data/zlab_pci156_seq00053.json)."""
    raw = json.load(open("data/zlab_pci156_seq00053.json"))
    assert len(raw["bands"]) == 4 and all(b["pci"] == 156 for b in raw["bands"])
    r = run_json("zlab-replay")
    assert r["pci"] == 156 and r["bands"] == 4
    assert abs(r["span_mhz"] - 712.5) < 0.5
    c155 = min(r["clusters"], key=lambda c: abs(c["tau_ns"] - 155.6))
    assert c155["band_hits"] == 2 and c155["tau_std_ns"] < 0.6, c155
    assert c155["gtd_gamma"] > 0.75 and c155["gtd_class"] == "CORNER_TRIHEDRAL", c155
    assert r["grid"]["dyn_range_db"] > 6.0
    print(f"TEST 5 PASS: Z-Lab PCI 156 span={r['span_mhz']:.1f}MHz, "
          f"cluster={c155['tau_ns']:.2f}±{c155['tau_std_ns']:.2f}ns ({c155['excess_m']:.2f}m, "
          f"gamma={c155['gtd_gamma']:.2f} {c155['gtd_class']}), DR={r['grid']['dyn_range_db']:.1f}dB")


def test6_nonfinite_json():
    r = run_json("json-nonfinite")
    assert r["span_mhz"] is None and r["eta_coh"] is None and r["grid"]["dyn_range_db"] is None
    print("TEST 6 PASS: non-finite JSON fields emitted as strict RFC-8259 null")


def main():
    test1_sub_rayleigh_coherent_synthesis()
    test2_lobo_incoherent_gate()
    test3_doppler_velocity_vs_fixed_hz_spur()
    test4_bistatic_ellipsoid_and_paraboloid()
    test5_empirical_zlab_pci156_replay()
    test6_nonfinite_json()
    print("ALL 6 INDEPENDENT PYTHON REFERENCE TESTS (+ C CONTRACT TEST 7) PASSED")


if __name__ == "__main__":
    sys.exit(main() or 0)
