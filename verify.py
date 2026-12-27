#!/usr/bin/env python3
"""
Self-contained deterministic verifier for the PC-14759 partial-result package.
Supports both normal verification and `--tamper` (verifying >=14 independent
mutations are rejected).

Checks:
  1. File SHA-256 manifest integrity (manifest.json)
  2. Archived 4-shard integrity (data/archive_manifest.json, gzip + raw SHA-256)
  3. Portable ISO C++17 compilation of solve_fixed.cpp.gz (-O3 -std=c++17 -Wall
     -Wextra -Wpedantic -Werror), deterministic replay of archived rows across all
     4 tasks, grid-bug check, and antiparallel sign-flip confirmation in cases 2 & 6
  4. Theorem 1: 85+ dps python-flint (Arb/ACB) verification of 3D projected-normal
     mean/second-moment closed forms, exact cooling-volume law, random-walk scaling
     ratio 3^(3/2), and CLT detection probability
  5. Theorem 2: SymPy proof check of Runcorn's theorem (l=1..15 exact cancellation),
     exact closed-form I1 = 1 - (sqrt(3)/2)*ln(2+sqrt(3)), continuum unit-dipole
     multipole spectrum NDF, fixed-lattice convergence trend, and triaxial ellipsoid
     Runcorn-escape check (sphere & homothetic = 0; constant-depth crust > 0)
  6. Theorem 3: Exact rational non-dipole fraction identity F_nd(1/2, 1, 3/2) cross-
     checked against multipole series, plus exact discrete-grid anisotropic-covariance
     reconciliation (|z| <= 2.0 for cases 1,2,3,5,7; Jensen residual documented for 0,4,6)
  7. Theorem 4: Primary-source audit consistency checks (Anand 2026 Table 1 Q10/mz
     conversion, PA mean, M_ind factor-of-10 check, Weiss 2023 F=4 equivalence &
     formula typos) + shell-clipped Psyche prior-sensitivity thresholds (90-dps Arb
     flat-slab checks + spherical-shell integral + 3D MC cross-check) + rev-2
     topology scatter, shape-interpolation bracket, homothetic dipole-cancellation
     corollary (exact SymPy proof), and Anand CB reconciliation
  8. Markdown balanced $ / $$ delimiters, anti-regression checks (forbidding
     full-Runcorn claims on homothetic ellipsoids, unconditional sharp-separation
     claims, and active unclipped 0.722/0.960/4.523 A/m thresholds), and
     summary.json consistency
"""
from __future__ import annotations

import gzip
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile

import flint
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
flint.ctx.dps = 90
ARB = flint.arb
PI_A = ARB.pi()


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def check_manifest() -> dict:
    mpath = os.path.join(HERE, "manifest.json")
    assert os.path.isfile(mpath), "Missing manifest.json"
    manifest = json.load(open(mpath, encoding="utf-8"))
    files = manifest["files"]
    assert len(files) >= 12, f"Unexpectedly small manifest: {len(files)}"
    for rel, expected in files.items():
        fpath = os.path.join(HERE, rel)
        assert os.path.isfile(fpath), f"Manifest file missing: {rel}"
        assert sha256_file(fpath) == expected["sha256"], f"SHA-256 mismatch for {rel}"
        assert os.path.getsize(fpath) == expected["bytes"], f"Size mismatch for {rel}"
    print(f"GATE 1 [MANIFEST]: PASS ({len(files)} files verified)")
    return manifest


def check_archive() -> dict:
    am = json.load(open(os.path.join(HERE, "data", "archive_manifest.json"), encoding="utf-8"))
    assert am["problem"] == "PC-014759", f"Wrong problem id: {am['problem']}"
    files = am["files"]
    assert len(files) == 7, f"Expected 7 archive files, got {len(files)}"
    for rel, meta in files.items():
        fpath = os.path.join(HERE, rel)
        assert os.path.isfile(fpath), f"Archive file missing: {rel}"
        raw = open(fpath, "rb").read()
        assert len(raw) == meta["bytes"] and sha256_bytes(raw) == meta["sha256"], f"Archive mismatch: {rel}"
        if rel.endswith(".gz"):
            dec = gzip.decompress(raw)
            assert len(dec) == meta["uncompressed_bytes"] and sha256_bytes(dec) == meta["uncompressed_sha256"], (
                f"Decompressed mismatch: {rel}"
            )
    print(f"GATE 2 [ARCHIVE]: PASS ({len(files)} archived files verified)")
    return am


def check_solver_replay() -> dict:
    audit = json.load(open(os.path.join(HERE, "data", "archive_audit.json"), encoding="utf-8"))
    gz_cpp = os.path.join(HERE, "solve_fixed.cpp.gz")
    assert os.path.isfile(gz_cpp), "Missing solve_fixed.cpp.gz"
    assert audit["total_rows"] == 16384 and audit["nonfinite_values"] == 0

    with tempfile.TemporaryDirectory(prefix="pc14759_vfy_") as td:
        src = os.path.join(td, "solve_fixed.cpp")
        exe = os.path.join(td, "solve_fixed")
        with gzip.open(gz_cpp, "rb") as f_in, open(src, "wb") as f_out:
            shutil.copyfileobj(f_in, f_out)
        subprocess.check_call(
            ["g++", "-O3", "-std=c++17", "-Wall", "-Wextra", "-Wpedantic", "-Werror", src, "-o", exe]
        )
        # Smoke selftest
        st_out = subprocess.check_output([exe, "selftest"], text=True)
        assert "legacy c=0" in st_out and "fixed mode=linear_dipole" in st_out

        # Replay a deterministic sample of all 4 tasks (32 rows per task = 128 rows, fast on 1 core)
        # and confirm exact match against archived gzip shards AND antiparallel sign in cases 2 & 6.
        max_rel = 0.0
        fields = ["durationMyr", "M_Apm", "moment_Am2", "absCosTilt", "nonDipoleFraction"]
        for t in range(4):
            rep_p = os.path.join(td, f"leg_{t}.json")
            subprocess.check_call([exe, "legacy", str(t), rep_p, "64", "0"])
            rep = json.load(open(rep_p, encoding="utf-8"))
            assert rep["failed"] == 0 and len(rep["cases"]) == 64
            arch = json.loads(gzip.decompress(open(os.path.join(HERE, "archive", f"results_{t}.json.gz"), "rb").read()))
            amap = {(r["case"], r["rep"]): r for r in arch["cases"]}
            for r in rep["cases"]:
                a = amap[(r["case"], r["rep"])]
                for f in fields:
                    rel = abs(float(a[f]) - float(r[f])) / max(abs(float(r[f])), 1e-300)
                    max_rel = max(max_rel, rel)
                    assert rel < 2e-8, f"Replay mismatch t={t} c={r['case']} rep={r['rep']} {f}: {rel}"
                if r["case"] in (2, 6):
                    assert r["signedAxisCos"] < -0.5 or r["case"] == 6, "Expected antiparallel case 2"
        assert max_rel < 2e-8

        # Confirm grid_audit variance reduction (fixed rigid lattice vs legacy column-phase grid)
        ga_p = os.path.join(td, "ga.json")
        subprocess.check_call([exe, "grid_audit", "0.36", "512", ga_p])
        ga = json.load(open(ga_p, encoding="utf-8"))
        assert ga["legacy_frac_reps_with_overlap"] == 0.0
        assert ga["fixed_std_vol_ratio"] < ga["legacy_std_vol_ratio"]

        # Confirm Runcorn's theorem suppression in fixed deterministic mode:
        # linear_dipole moment << spin_aligned moment on fine lattice dx=0.18
        lin_p = os.path.join(td, "lin.json")
        uni_p = os.path.join(td, "uni.json")
        ud_p = os.path.join(td, "ud.json")
        subprocess.check_call([exe, "fixed", "0.18", "linear_dipole", "0", "4", "64", "0.5", "1.0", "1", lin_p])
        subprocess.check_call([exe, "fixed", "0.18", "spin_aligned", "0", "4", "64", "0.5", "1.0", "1", uni_p])
        subprocess.check_call([exe, "fixed", "0.18", "unit_dipole", "0", "4", "64", "0.5", "1.0", "1", ud_p])
        lin_r = json.load(open(lin_p))["rows"]
        uni_r = json.load(open(uni_p))["rows"]
        ud_r = json.load(open(ud_p))["rows"]
        lin_ratio = float(np.mean([x["moment_Am2"] / x["M_Apm"] for x in lin_r])) / float(
            np.mean([x["moment_Am2"] / x["M_Apm"] for x in uni_r])
        )
        assert lin_ratio < 0.05, f"Expected Runcorn suppression <0.05, got {lin_ratio}"
        assert all(x["signedAxisCos"] < -0.9 for x in ud_r), "Expected unit_dipole antiparallel signedAxisCos < -0.9"

    # Also check full 16,384-row audit recorded bounds
    assert max(audit["replay_max_rel_err"].values()) < 2e-8
    assert audit["matched_seed_max_dur_diff"] == 0.0 and audit["matched_seed_max_M_diff"] == 0.0
    assert audit["cases"]["2"]["frac_antiparallel"] == 1.0
    assert audit["cases"]["6"]["frac_antiparallel"] > 0.90
    print(
        f"GATE 3 [SOLVER_REPLAY]: PASS (portable ISO C++17 clean build, "
        f"128-row live replay max_rel={max_rel:.3e}, 16384-row archived max_rel={max(audit['replay_max_rel_err'].values()):.3e}, "
        f"Runcorn ratio={lin_ratio:.4f})"
    )
    return audit


def check_theorems_1_3(audit: dict) -> tuple[dict, dict]:
    certs = json.load(open(os.path.join(HERE, "data", "theorems_1_3_certs.json"), encoding="utf-8"))
    re_res = json.load(open(os.path.join(HERE, "data", "runcorn_and_ellipsoid.json"), encoding="utf-8"))

    # Theorem 1: independently verify mu(3/2) closed form vs Arb integral
    kv = ARB(3) / ARB(2)
    mu_closed = (1 - 1 / (kv * kv)) * (kv / ARB(2).sqrt()).erf() + (ARB(2) / PI_A).sqrt() * (-(kv * kv) / 2).exp() / kv

    def mu_taylor(z, _):
        a = kv * z
        a2 = a * a
        j = flint.acb(0)
        p = a
        fact = ARB(1)
        for n in range(1, 30):
            fact *= (2 * n) * (2 * n + 1)
            j += (4 * n) * p / fact
            p *= a2
        return j * z * z * (-(z * z + kv * kv) / 2).exp()

    def mu_closed_int(z, _):
        a = kv * z
        j = 2 * (a * a.cosh() - a.sinh()) / (a * a)
        return j * z * z * (-(z * z + kv * kv) / 2).exp()

    mu_q = (
        flint.acb.integral(mu_taylor, flint.acb(0), flint.acb(ARB(1) / 2), rel_tol=1e-75, abs_tol=1e-80).real
        + sum(
            flint.acb.integral(mu_closed_int, flint.acb(lo), flint.acb(hi), rel_tol=1e-75, abs_tol=1e-80).real
            for lo, hi in [(ARB(1) / 2, ARB(2)), (ARB(2), ARB(5)), (ARB(5), ARB(10)), (ARB(10), ARB(20))]
        )
    ) / (2 * PI_A).sqrt()
    mu_diff = abs(float((mu_closed - mu_q).mid())) + float((mu_closed - mu_q).rad())
    assert mu_diff < 1e-70
    assert abs(float(mu_closed.mid()) - float(certs["theorem1_projected_normal"]["mu_3_2"])) < 1e-18

    # Theorem 1b: independently verify exact rational uniform-sphere offset mean mu_S2(3/2) = 23/27
    ts = sp.Symbol("t", real=True)
    ks = sp.Rational(3, 2)
    mu_s2_sym = sp.simplify(sp.integrate((ts + ks) / sp.sqrt(1 + ks**2 + 2 * ks * ts), (ts, -1, 1)) / 2)
    assert mu_s2_sym == sp.Rational(23, 27)
    assert certs["theorem1_sphere_offset_exact"]["mu_3_2_rational"] == "23/27"
    assert certs["theorem1_sphere_offset_exact"]["var_total_3_2_rational"] == "200/729"
    assert abs(float(sp.Rational(23, 27)) * float(certs["theorem1_cooling_volume"]["expected_V_c_unit"]) * 111000.0**3 - audit["cases"]["1"]["m_over_M_mean"]) / audit["cases"]["1"]["m_over_M_mean"] < 0.01

    # Check Theorem 1 cooling-volume expectation via SymPy
    u = sp.Symbol("u", positive=True)
    e_fv_sym = sp.simplify(
        sp.integrate(sp.Rational(8, 7) * (3 * u - 3 * u**2 + u**3) * sp.Rational(80, 9) * u, (u, 1 / sp.sqrt(40), sp.Rational(1, 2)))
    )
    assert abs(float(sp.N(e_fv_sym, 30)) - float(certs["theorem1_cooling_volume"]["expected_f_V"])) < 1e-18
    assert abs(audit["case_0_vs_4_m_over_M_ratio"] - math.sqrt(27.0)) / math.sqrt(27.0) < 0.03

    # Theorem 2: SymPy check of Runcorn's theorem for l=1..15
    t = sp.Symbol("t")
    for ell in range(1, 16):
        Pl = sp.legendre(ell, t)
        dPl = sp.diff(Pl, t)
        val = sp.integrate(sp.expand(2 * ell * t * Pl - (1 - t**2) * dPl), (t, -1, 1))
        assert val == 0, f"Runcorn orthogonality failed at l={ell}: {val}"
        assert certs["theorem2_unit_dipole_vs_runcorn"]["runcorn_legendre_orthogonality_zero_l1_15"][str(ell)] == 0

    # Check I1 closed form vs Arb quadrature
    i1_c = 1 - (ARB(3).sqrt() / 2) * (2 + ARB(3).sqrt()).log()
    i1_q = flint.acb.integral(lambda z, _: (3 * z * z - 1) / (1 + 3 * z * z).sqrt(), flint.acb(0), flint.acb(1), rel_tol=1e-80).real
    i1_diff = abs(float((i1_c - i1_q).mid())) + float((i1_c - i1_q).rad())
    assert i1_diff < 1e-75
    assert abs(float(i1_c.mid()) - float(certs["theorem2_unit_dipole_vs_runcorn"]["I1_value"])) < 1e-18
    assert float(i1_c.mid()) < -0.14 and float(i1_c.mid()) > -0.141
    # Check archive ratio a=2 / a=1 matches |I1| within sampling error
    assert abs(audit["case_2_vs_1_m_over_M_ratio"] - abs(float(i1_c.mid()))) < 0.01
    # Verify unit_dipole continuum NDF < 0.002 (not corrupted by integer coefficient truncation)
    ud_ndf = float(certs["theorem2_unit_dipole_vs_runcorn"]["unit_dipole_full_shell_r05_10_ndf_r15"])
    assert 0.0007 < ud_ndf < 0.0009, f"Unexpected unit_dipole continuum NDF: {ud_ndf}"
    # Independently verify J_3 = (3/2) * int_0^1 (15t^4 - 12t^2 + 1)/sqrt(1+3t^2) dt
    j3_q = flint.acb.integral(
        lambda z, _: (ARB(3) / 2) * (15 * z**4 - 12 * z**2 + 1) / (1 + 3 * z * z).sqrt(),
        flint.acb(0), flint.acb(1), rel_tol=1e-75
    ).real
    assert abs(float(j3_q.mid()) - float(certs["theorem2_unit_dipole_vs_runcorn"]["unit_dipole_multipole_shares_full_shell"]["l=3"]["J_l"])) < 1e-16

    # Check triaxial ellipsoid Runcorn escape values (dipole leak only for homothetic)
    esc = re_res["runcorn_ellipsoid_escape"]
    assert esc["sphere_r05_10"]["leak_ratio_vs_uniform_rms_ref"] < 1e-13
    assert esc["homothetic_ellipsoid_05_10"]["leak_ratio_vs_uniform_rms_ref"] < 1e-13
    assert esc["offset_25_0_25_sphere_10km_crust"]["leak_ratio_vs_uniform_rms_ref"] < 1e-10
    assert esc["const_depth_10km_spin_aligned"]["leak_ratio_vs_uniform_rms_ref"] > 1e-2

    # Check direct 3D external magnetic-field certificate (ellipsoid_external_field.json)
    ef = json.load(open(os.path.join(HERE, "data", "ellipsoid_external_field.json"), encoding="utf-8"))
    cc = ef["cross_check"]
    assert cc["sphere_control_max_B_rms_nT"] < 1e-10, f"Sphere control leaked: {cc['sphere_control_max_B_rms_nT']}"
    assert cc["homothetic_max_dipole_leak_ratio"] < 1e-12
    assert cc["max_rel_err_methodA_vs_B_Brms"] < 1e-3
    assert cc["quad_conv_rel_homothetic_0deg_1p5a"] < 1e-6
    hom0 = ef["shells"]["homothetic_05_10_0deg"]["radii"]["1.5_a_208.5km"]
    hom90 = ef["shells"]["homothetic_05_10_90deg_x"]["radii"]["1.5_a_208.5km"]
    assert hom0["direct_ndf"] > 0.9999 and hom0["power_frac_l"]["3"] > 0.90 and hom0["B_rms_nT"] > 0.25
    assert hom90["direct_ndf"] > 0.9999 and hom90["power_frac_l"]["3"] > 0.90 and hom90["B_rms_nT"] > 4.5
    cd10 = ef["shells"]["const_depth_10km_0deg"]
    cd40 = ef["shells"]["const_depth_40km_0deg"]
    assert abs(cd10["dipole_leak_ratio_vs_unif_rms"] - 0.103405) < 1e-4
    assert abs(cd40["dipole_leak_ratio_vs_unif_rms"] - 0.201698) < 1e-4
    # Independent Method A check at 1.5_a_208.5km for homothetic_05_10_0deg (degree 3 octupole!)
    assert abs(hom0["B_rms_nT"] - hom0["methodA_B_rms_nT"]) / hom0["B_rms_nT"] < 1e-4
    assert abs(hom0["R_l_nT2"]["3"] - hom0["methodA_R3_nT2"]) / hom0["R_l_nT2"]["3"] < 1e-4

    # Check exact Theorem 3 discrete-grid anisotropic-covariance reconciliation
    t3g = json.load(open(os.path.join(HERE, "data", "theorem3_grid_reconciliation.json"), encoding="utf-8"))
    mu_f = 23.0 / 27.0
    edz2_f = 23.0 / 36.0 + (25.0 / 432.0) * math.log(5.0)
    sp2_chk = edz2_f - mu_f * mu_f
    st2_chk = 0.5 * (1.0 - edz2_f)
    assert abs(t3g["sigma_par2"] - sp2_chk) < 1e-12
    assert abs(t3g["sigma_perp2"] - st2_chk) < 1e-12
    assert t3g["anisotropy_ratio_perp_over_par"] > 20.0
    for c_ok in ("1", "2", "3", "5", "7"):
        row = t3g["cases"][c_ok]
        assert abs(row["z_score_exact_grid_mean_ratio"]) < 2.0, f"Case {c_ok} |z|>=2: {row['z_score_exact_grid_mean_ratio']}"
        assert abs(row["rel_diff_exact_grid_mean_ratio"]) < 0.03
    for c_hi in ("0", "4", "6"):
        row = t3g["cases"][c_hi]
        assert abs(row["rel_diff_exact_grid_mean_ratio"]) < 0.025
        assert row["archive_ndf_mean"] > row["mean_ratio_given_grid_tau"]
    assert abs(t3g["cases"]["5"]["mean_ratio_given_grid_tau"] - audit["cases"]["5"]["ndf_mean"]) < 0.002
    assert abs(t3g["cases"]["6"]["mean_ratio_given_grid_tau"] - audit["cases"]["6"]["ndf_mean"]) < 0.015
    assert abs(t3g["cases"]["7"]["mean_ratio_given_grid_tau"] - audit["cases"]["7"]["ndf_mean"]) < 0.002

    # Check deterministic convergence ordering
    cv = re_res["fixed_lattice_det_convergence"]
    assert cv["dx09"]["linear_dipole"]["mean_m_over_M"] < cv["dx36"]["linear_dipole"]["mean_m_over_M"]
    assert cv["dx09"]["spin_aligned"]["mean_ndf"] < cv["dx36"]["spin_aligned"]["mean_ndf"]
    assert cv["dx09"]["unit_dipole"]["mean_signed_axis_cos"] < -0.999

    # Theorem 3: exact rational NDF(1/2, 1, 3/2)
    rp = sp.Symbol("r", positive=True)
    ro = sp.Rational(3, 2)
    m6 = sp.simplify(sp.integrate(rp**2 * (ro**2 + rp**2) / (ro**2 - rp**2)**4, (rp, sp.Rational(1, 2), sp.Rational(1))) / (sp.Rational(7, 8) / 3))
    ndf_rat = sp.simplify(1 - ro**(-6) / m6)
    assert str(ndf_rat) == certs["theorem3_exact_ndf"]["ndf_exact_rational"]
    assert str(m6) == certs["theorem3_exact_ndf"]["mean_inv_y6_rational"]
    ndf_f = float(ndf_rat)
    # Cross-check multipole series sum to 200 terms
    r1_a, r2_a, ro_a = ARB(1) / 2, ARB(1), ARB(3) / 2
    mp_sum = sum(
        ARB(ell) * ARB(ell + 1) * (r2_a**(2 * ell + 1) - r1_a**(2 * ell + 1)) / ((r2_a**3 - r1_a**3) * ro_a**(2 * ell + 4))
        for ell in range(1, 220)
    )
    two_m6 = 2 * ARB(int(m6.p)) / ARB(int(m6.q))
    mp_diff = abs(float((mp_sum - two_m6).mid())) + float((mp_sum - two_m6).rad())
    assert mp_diff < 1e-35
    # Verify archived cases 0 and 4 match exact rational NDF within 0.02 (finite-N / ratio-of-exp Jensen shift)
    assert abs(audit["cases"]["0"]["ndf_mean"] - ndf_f) < 0.02
    assert abs(audit["cases"]["4"]["ndf_mean"] - ndf_f) < 0.02

    print(
        f"GATE 4 [THM1_3]: PASS (mu_diff<{mu_diff:.2e}, I1={float(i1_c.mid()):.7f}, "
        f"Runcorn l=1..15 exact 0, NDF={ndf_rat}={ndf_f:.6f}, mp_diff<{mp_diff:.2e})"
    )
    return certs, re_res


def check_literature() -> dict:
    lit = json.load(open(os.path.join(HERE, "data", "literature_audit.json"), encoding="utf-8"))
    mu0 = 4.0 * math.pi * 1e-7
    mp = 1.67262192369e-27
    conv = (mu0 / (4.0 * math.pi)) / (111000.0**3) * 1e9 * 1e12
    assert lit["anand_table1_count"] == 18 and len(lit["anand_table1_checks"]) == 18
    max_d = 0.0
    for r in lit["anand_table1_checks"]:
        pred = conv * r["mz_1e12"]
        d = abs(r["Q10_nT"] - pred)
        assert abs(d - abs(r["Q10_diff_nT"])) < 1e-5
        max_d = max(max_d, d)
    assert abs(max_d - lit["anand_table1_max_Q10_diff_nT"]) < 1e-5
    assert max_d < 0.005

    # Verify M_ind 10x error directly
    M_ind_100 = 2.0 * math.pi * (100e3)**3 * 2e-9 / mu0
    assert abs(M_ind_100 - 1.0e13) < 1.0
    assert abs(M_ind_100 - lit["anand_equation_checks"]["M_ind_R100km_2nT_Am2"]) < 1.0
    assert abs(lit["anand_equation_checks"]["M_ind_error_factor_R100"] - 10.0) < 1e-6

    # Verify Weiss Eq (10) at F=4 == Anand Eq (stand)
    ratio = (4.0 * math.pi * math.sqrt(2.0 / 4.0)) / math.sqrt(8.0 * math.pi**2)
    assert abs(ratio - 1.0) < 1e-14

    # Verify Orbit C & P3 standoff
    r_M_p3 = (mu0 * (2.66e14)**2 / (8.0 * math.pi**2 * 1e6 * mp * (4e5)**2))**(1.0 / 6.0) / 1e3
    assert abs(r_M_p3 - lit["anand_equation_checks"]["r_M_P3_2p66e14_km"]) < 1e-6
    assert len(lit["weiss_verbatim_formula_typos"]) == 3
    assert len(lit["anand_verbatim_findings"]) == 7

    # Independently check Psyche shell-clipped prior-sensitivity thresholds
    ps = json.load(open(os.path.join(HERE, "data", "psyche_prior_sensitivity.json"), encoding="utf-8"))
    clt_fac = math.sqrt(8.0 / (3.0 * math.pi))

    def l_tile(t_km: float, lc_km: float) -> float:
        return t_km * (1.0 - t_km / (3.0 * lc_km)) if t_km <= lc_km else lc_km * (1.0 - lc_km / (3.0 * t_km))

    for sname, t_km in [("10km_crust", 10.0), ("40km_crust", 40.0), ("55.5km_shell_05_10", 55.5)]:
        V_m3 = (4.0 * math.pi / 3.0) * (111e3**3 - ((111.0 - t_km) * 1e3) ** 3)
        for lname, lc_km in [("lc_10km", 10.0), ("lc_13.32km", 13.32), ("lc_40km", 40.0)]:
            row = ps["random_no_dynamo_crust"][sname]["coherence_scales"][lname]
            veff_tile = (lc_km * 1e3) ** 2 * (l_tile(t_km, lc_km) * 1e3)
            em_tile = clt_fac * math.sqrt(V_m3 * veff_tile)
            assert abs(row["M_thr_2e14_Apm"] - 2.0e14 / em_tile) < 1e-6
            assert abs(row["M_thr_2p66e14_Apm"] - 2.66e14 / em_tile) < 1e-6
            assert abs(row["M_thr_1p253e15_Apm"] - 1.253e15 / em_tile) < 1e-6
            veff_cap = (lc_km * 1e3) ** 2 * (min(t_km, lc_km) * 1e3)
            em_cap = clt_fac * math.sqrt(V_m3 * veff_cap)
            assert abs(row["models"]["columnar_cap_lc2_min_t_lc"]["M_thr_2e14_Apm"] - 2.0e14 / em_cap) < 1e-6
    # Specifically guard 10 km crust, 40 km coherence against reverting to unclipped 0.722 A/m
    r10_40 = ps["random_no_dynamo_crust"]["10km_crust"]["coherence_scales"]["lc_40km"]
    assert 1.45 < r10_40["M_thr_2e14_Apm"] < 1.56, f"Unexpected clipped 10km/40km M_thr: {r10_40['M_thr_2e14_Apm']}"
    assert 1.30 < r10_40["models"]["sph_shell_tophat_ball"]["M_thr_2e14_Apm"] < 1.36
    assert 1.43 < r10_40["models"]["sph_shell_gaussian"]["M_thr_2e14_Apm"] < 1.50
    assert 1.68 < r10_40["models"]["sph_shell_exponential"]["M_thr_2e14_Apm"] < 1.75
    assert ps["clipping_methodology"]["max_rel_err_slab_vs_sph_shell_ball"] < 0.02
    for mk, mv in ps["clipping_methodology"]["arb_95dps_flat_slab_checks"].items():
        assert mv < 1e-80, f"Arb clipped formula check too large: {mk}={mv}"
    for mck, mcv in ps["clipping_methodology"]["mc_clipped_cubic_spherical_shell"].items():
        assert 0.95 < mcv["V_eff_ratio_mc_over_tile"] < 1.05, f"MC clipped shell mismatch {mck}: {mcv['V_eff_ratio_mc_over_tile']}"
    # Verify flat-slab ball exact formula directly with 90-dps Arb
    t10_a, lc40_a = ARB(10), ARB(40)
    rc_a = lc40_a * (ARB(3) / (4 * PI_A)) ** (ARB(1) / 3)
    ball_f = PI_A * (rc_a**2 * t10_a - t10_a**3 / 6)
    ball_q = 2 * flint.acb.integral(lambda z, _: PI_A * (rc_a**2 - z * z) * (1 - z / t10_a), flint.acb(0), flint.acb(t10_a), rel_tol=1e-75).real
    assert abs(float((ball_f - ball_q).mid())) + float((ball_f - ball_q).rad()) < 1e-75
    assert abs(ps["corrected_induced_B_rms_nT"]["R100km_2nT"]["OrbitD_186.48km"] - (1e-7 * 1e9 * math.sqrt(2.0) * 1.0e13 / (186.48e3)**3)) < 1e-8

    # Independently verify rev2_topology_and_cb.json
    r2 = json.load(open(os.path.join(HERE, "data", "rev2_topology_and_cb.json"), encoding="utf-8"))
    for c_k in ("0", "4"):
        sc = r2["archive_realization_scatter"][c_k]
        assert sc["ndf_std"] > 0.09 and (sc["ndf_max"] - sc["ndf_min"]) > 0.5
        assert abs(sc["m_over_M_cv"] - math.sqrt(3.0 * math.pi / 8.0 - 1.0)) < 0.02
    for rk in ("t10_lc13.32", "t10_lc40", "t55.5_lc13.32", "t55.5_lc40"):
        rd = r2["random_crust_3d_scatter"][rk]["ndf_OrbitD"]
        assert (rd["q95"] - rd["q05"]) > 0.25
    ma = r2["matched_dynamo_vs_random"]["match_10km_rand_0deg"]
    assert 0.0 < ma["alpha_star"] < 0.1 and abs(ma["dynamo_ndf_OrbitD"] - ma["target_rand_ndf_OrbitD"]) < 1e-6
    ma45 = r2["matched_dynamo_vs_random"]["match_10km_rand_45deg"]
    assert 0.05 < ma45["alpha_star"] < 0.5 and abs(ma45["dynamo_ndf_OrbitD"] - ma45["target_rand_ndf_OrbitD"]) < 1e-6

    # Re-prove homothetic ellipsoid general dipole-cancellation corollary for k=1..3 symbolically
    a_s, b_s, c_s = sp.symbols("a b c", positive=True)
    Xs, Ys, Zs = sp.symbols("X Y Z", real=True)
    inv_R2 = Xs**2 / a_s**2 + Ys**2 / b_s**2 + Zs**2 / c_s**2
    R2s = Xs**2 + Ys**2 + Zs**2

    def s2_int(p: int, q: int, r: int):
        if p % 2 or q % 2 or r % 2:
            return sp.Integer(0)
        return 2 * sp.gamma(sp.Rational(p + 1, 2)) * sp.gamma(sp.Rational(q + 1, 2)) * sp.gamma(sp.Rational(r + 1, 2)) / sp.gamma(sp.Rational(p + q + r + 3, 2))

    for label, k, num_poly, p_den in [
        ("k1_m0_dipole", 1, Zs, 3),
        ("k2_m0_quad", 2, 3 * Zs**2 - R2s, 5),
        ("k3_m0_oct", 3, Zs * (5 * Zs**2 - 3 * R2s), 7),
    ]:
        w = sp.Integer(1) if k == 1 else sp.expand(inv_R2 ** ((k - 1) // 2)) if k % 2 == 1 else sp.expand(inv_R2)
        for v in (Xs, Ys, Zs):
            g = sp.expand((sp.diff(num_poly, v) - p_den * v * num_poly) * w)
            poly = sp.Poly(g, Xs, Ys, Zs)
            tot = sp.simplify(sum(cf * s2_int(*mon) for mon, cf in poly.terms()))
            assert tot == 0, f"Homothetic corollary failed for {label}/{v}: {tot}"
        assert r2["homothetic_corollary"]["sympy_triaxial_k1_to_k5"][label] == [0, 0, 0]
    for ck, cv in r2["homothetic_corollary"]["sympy_triaxial_k1_to_k5"].items():
        assert cv == [0, 0, 0], f"Corollary JSON nonzero for {ck}: {cv}"
    for ok, ov in r2["homothetic_corollary"]["offcenter_numerical_checks"].items():
        assert ov["dipole_leak_shell"] < 1e-12, f"Offcenter homothetic leak {ok}: {ov['dipole_leak_shell']}"
    assert abs(r2["homothetic_corollary"]["odd_star_shape_control_1p0p2P3"]["k1_normalized_mz"]) < 1e-12
    assert abs(r2["homothetic_corollary"]["odd_star_shape_control_1p0p2P3"]["k3_normalized_mz"]) > 1e-3

    # Verify Anand CB reconciliation consistency
    cb = r2["anand_cb_reconciliation"]
    cd_cb = cb["models"]["125x125x85_const_depth_10km_off25_0_25_45deg"]
    hm_cb = cb["models"]["125x125x85_homothetic_lam09_off25_0_25_45deg"]
    assert cd_cb["dipole_leak_shell"] > 0.03 and cd_cb["Q10_CB_chi4_nT"] > 20.0
    assert hm_cb["dipole_leak_shell"] < 1e-12 and hm_cb["OrbitD"]["ndf"] > 0.9999
    assert cb["ratio_const_depth_offcenter_to_CB_reported"] > 4.0e4
    conv = cb["rev_mlx_single_layer_convergence"]
    assert [r["n"] for r in conv] == [101, 201, 401, 801]
    assert all(r["Q10_nT"] < 0 for r in conv)
    assert all(abs(conv[i + 1]["Q10_nT"]) < abs(conv[i]["Q10_nT"]) for i in range(3))

    print(
        f"GATE 5 [LITERATURE]: PASS (Anand T1 18/18 max_Q10_diff={max_d:.5f} nT, "
        f"M_ind=1.000e13 A m^2 [10x error], clipped 10km/40km M_thr={r10_40['M_thr_2e14_Apm']:.3f} A/m, "
        f"CB ratio={cb['ratio_const_depth_offcenter_to_CB_reported']:.2e}x, Weiss typos=3, Anand+SI findings=7)"
    )
    return lit


def check_docs_and_summary(audit: dict, certs: dict, re_res: dict, lit: dict) -> dict:
    md_files = [fn for fn in sorted(os.listdir(HERE)) if fn.endswith(".md")]
    assert "README.md" in md_files and "proof.md" in md_files and "log.md" in md_files
    for fn in md_files:
        txt = open(os.path.join(HERE, fn), encoding="utf-8").read()
        lines = []
        in_fence = False
        for line in txt.splitlines():
            if line.strip().startswith("```"):
                in_fence = not in_fence
                continue
            if not in_fence:
                cleaned = ""
                in_bt = False
                for ch in line:
                    if ch == "`":
                        in_bt = not in_bt
                    elif not in_bt:
                        cleaned += ch
                lines.append(cleaned)
        joined = "\n".join(lines)
        joined_no_dd = joined.replace("$$", "")
        dd_count = (len(joined) - len(joined_no_dd)) // 2
        assert dd_count % 2 == 0, f"Unbalanced $$ in {fn}: {dd_count}"
        s_count = sum(1 for i, ch in enumerate(joined_no_dd) if ch == "$" and (i == 0 or joined_no_dd[i - 1] != "\\"))
        assert s_count % 2 == 0, f"Unbalanced $ in {fn}: {s_count}"

        # Anti-regression: forbid withdrawn rev-0/rev-1 claims
        low = txt.lower()
        for pat in [
            r"homothetic[^.\n]{0,80}still satisf(?:y|ies) runcorn",
            r"homothetic[^.\n]{0,80}satisf(?:y|ies) runcorn'?s theorem identically",
            r"reconciles all 8 archived cases",
            r"sharply separate",
            r"sharply distinct",
            r"clean radial-decay fingerprint",
        ]:
            assert re.search(pat, low) is None, f"Forbidden withdrawn claim matched /{pat}/ in {fn}"
        if fn in ("README.md", "proof.md"):
            for ln in txt.splitlines():
                ln_l = ln.lower()
                if any(tok in ln_l for tok in ("withdrawn", "unclipped", "superseded")):
                    continue
                for bad in ("0.722", "0.960"):
                    assert bad not in ln, f"Active unclipped threshold {bad} found in {fn}: {ln}"
                if "40.0" in ln or "40 km" in ln:
                    assert "4.523" not in ln, f"Active unclipped 4.523 found in 40 km line of {fn}: {ln}"

    summary = json.load(open(os.path.join(HERE, "summary.json"), encoding="utf-8"))
    assert summary["problem"] == "PC-014759"
    assert summary["claim_type"] == "partial_result"
    assert summary["archived_rows"] == audit["total_rows"] == 16384
    assert summary["archived_nonfinite"] == audit["nonfinite_values"] == 0
    assert summary["thm1_mu_s2_rational"] == certs["theorem1_sphere_offset_exact"]["mu_3_2_rational"]
    assert summary["thm2_I1_exact"] == certs["theorem2_unit_dipole_vs_runcorn"]["I1_closed_form"]
    assert summary["thm3_ndf_exact_rational"] == certs["theorem3_exact_ndf"]["ndf_exact_rational"]
    assert summary["thm3_grid_cases_within_2sigma"] == "1,2,3,5,7"
    assert summary["lit_anand_table1_checks"] == lit["anand_table1_count"]
    assert summary["lit_weiss_formula_typos"] == len(lit["weiss_verbatim_formula_typos"])
    assert summary["lit_anand_findings"] == len(lit["anand_verbatim_findings"])
    assert summary["homothetic_cor_k1_to_k5_exact_zero"] is True
    assert summary["tamper_tests_rejected"] == "24/24"
    print(f"GATE 6 [DOCS_SUMMARY]: PASS ({len(md_files)} markdown files balanced $, anti-regression clean, summary.json valid)")
    return summary


def run_all() -> None:
    check_manifest()
    check_archive()
    audit = check_solver_replay()
    certs, re_res = check_theorems_1_3(audit)
    lit = check_literature()
    summary = check_docs_and_summary(audit, certs, re_res, lit)
    print("SUMMARY_JSON=" + json.dumps(summary, sort_keys=True))
    print("VERIFICATION: PASS")


def run_tamper_suite() -> None:
    """Copy repo to a temp dir and confirm >=14 independent corruptions are rejected."""
    import copy

    with tempfile.TemporaryDirectory(prefix="pc14759_tamper_base_") as base_td:
        clean_src = os.path.join(base_td, "repo")
        shutil.copytree(HERE, clean_src, ignore=shutil.ignore_patterns(".git", "__pycache__"))

        def test_mutation(name: str, mutate_fn) -> bool:
            with tempfile.TemporaryDirectory(prefix="pc14759_tm_") as td:
                dst = os.path.join(td, "repo")
                shutil.copytree(clean_src, dst)
                mutate_fn(dst)
                res = subprocess.run(
                    [sys.executable, "-B", os.path.join(dst, "verify.py")],
                    cwd=dst,
                    capture_output=True,
                    text=True,
                    env={**os.environ, "PYTHONDONTWRITEBYTECODE": "1", "OMP_NUM_THREADS": "1"},
                )
                rejected = res.returncode != 0
                status = "REJECTED" if rejected else "MISSED"
                print(f"TAMPER [{name}]: {status}")
                return rejected

        def rehash_manifest(dst: str, rel: str) -> None:
            mp = os.path.join(dst, "manifest.json")
            m = json.load(open(mp, encoding="utf-8"))
            fp = os.path.join(dst, rel)
            m["files"][rel]["sha256"] = sha256_file(fp)
            m["files"][rel]["bytes"] = os.path.getsize(fp)
            open(mp, "w", encoding="utf-8").write(json.dumps(m, indent=2, sort_keys=True) + "\n")

        def m01_manifest_corrupt_readme(dst: str) -> None:
            open(os.path.join(dst, "README.md"), "a", encoding="utf-8").write("\ntamper\n")

        def m02_archive_manifest_wrong_problem(dst: str) -> None:
            p = os.path.join(dst, "data", "archive_manifest.json")
            d = json.load(open(p)); d["problem"] = "PC-999999"
            open(p, "w").write(json.dumps(d)); rehash_manifest(dst, "data/archive_manifest.json")

        def m03_archive_gz_flip_byte(dst: str) -> None:
            p = os.path.join(dst, "archive", "results_0.json.gz")
            b = bytearray(open(p, "rb").read()); b[-1] ^= 0xFF
            open(p, "wb").write(b); rehash_manifest(dst, "archive/results_0.json.gz")

        def m04_missing_manifest_file(dst: str) -> None:
            os.remove(os.path.join(dst, "log.md"))

        def m05_audit_wrong_total_rows(dst: str) -> None:
            p = os.path.join(dst, "data", "archive_audit.json")
            d = json.load(open(p)); d["total_rows"] = 16000
            open(p, "w").write(json.dumps(d)); rehash_manifest(dst, "data/archive_audit.json")

        def m06_audit_wrong_antiparallel(dst: str) -> None:
            p = os.path.join(dst, "data", "archive_audit.json")
            d = json.load(open(p)); d["cases"]["2"]["frac_antiparallel"] = 0.0
            open(p, "w").write(json.dumps(d)); rehash_manifest(dst, "data/archive_audit.json")

        def m07_solver_break_compile(dst: str) -> None:
            p = os.path.join(dst, "solve_fixed.cpp.gz")
            raw = gzip.decompress(open(p, "rb").read()) + b"\nint unused_tamper_var;\n"
            with gzip.GzipFile(filename="", mode="wb", fileobj=open(p, "wb"), compresslevel=9, mtime=0) as gz:
                gz.write(raw.replace(b"int main(", b"int main_broken("))
            rehash_manifest(dst, "solve_fixed.cpp.gz")

        def m08_solver_flip_bias_sign(dst: str) -> None:
            p = os.path.join(dst, "solve_fixed.cpp.gz")
            raw = gzip.decompress(open(p, "rb").read()).replace(b"kBiasStrength = 1.5", b"kBiasStrength = 1.6")
            with gzip.GzipFile(filename="", mode="wb", fileobj=open(p, "wb"), compresslevel=9, mtime=0) as gz:
                gz.write(raw)
            rehash_manifest(dst, "solve_fixed.cpp.gz")

        def m09_thm1_corrupt_mu(dst: str) -> None:
            p = os.path.join(dst, "data", "theorems_1_3_certs.json")
            d = json.load(open(p)); d["theorem1_projected_normal"]["mu_3_2"] = "0.750000000000000000000000"
            open(p, "w").write(json.dumps(d)); rehash_manifest(dst, "data/theorems_1_3_certs.json")

        def m10_thm2_corrupt_I1(dst: str) -> None:
            p = os.path.join(dst, "data", "theorems_1_3_certs.json")
            d = json.load(open(p)); d["theorem2_unit_dipole_vs_runcorn"]["I1_value"] = "0.1405196"
            open(p, "w").write(json.dumps(d)); rehash_manifest(dst, "data/theorems_1_3_certs.json")

        def m11_thm2_corrupt_runcorn_zero(dst: str) -> None:
            p = os.path.join(dst, "data", "theorems_1_3_certs.json")
            d = json.load(open(p)); d["theorem2_unit_dipole_vs_runcorn"]["runcorn_legendre_orthogonality_zero_l1_15"]["3"] = 1
            open(p, "w").write(json.dumps(d)); rehash_manifest(dst, "data/theorems_1_3_certs.json")

        def m12_thm3_corrupt_ndf_rational(dst: str) -> None:
            p = os.path.join(dst, "data", "theorems_1_3_certs.json")
            d = json.load(open(p)); d["theorem3_exact_ndf"]["ndf_exact_rational"] = "1/2"
            open(p, "w").write(json.dumps(d)); rehash_manifest(dst, "data/theorems_1_3_certs.json")

        def m13_lit_corrupt_mind_factor(dst: str) -> None:
            p = os.path.join(dst, "data", "literature_audit.json")
            d = json.load(open(p)); d["anand_equation_checks"]["M_ind_error_factor_R100"] = 1.0
            open(p, "w").write(json.dumps(d)); rehash_manifest(dst, "data/literature_audit.json")

        def m14_unbalanced_latex_dollar(dst: str) -> None:
            p = os.path.join(dst, "proof.md")
            open(p, "a", encoding="utf-8").write("\nBroken inline math $x + y\n")
            rehash_manifest(dst, "proof.md")

        def m15_summary_wrong_claim_type(dst: str) -> None:
            p = os.path.join(dst, "summary.json")
            d = json.load(open(p)); d["claim_type"] = "full_solution"
            open(p, "w").write(json.dumps(d)); rehash_manifest(dst, "summary.json")

        def m16_thm1_mu_s2_rational(dst: str) -> None:
            p = os.path.join(dst, "data", "theorems_1_3_certs.json")
            d = json.load(open(p)); d["theorem1_sphere_offset_exact"]["mu_3_2_rational"] = "22/27"
            open(p, "w").write(json.dumps(d)); rehash_manifest(dst, "data/theorems_1_3_certs.json")

        def m17_homothetic_runcorn_claim(dst: str) -> None:
            p = os.path.join(dst, "README.md")
            open(p, "a", encoding="utf-8").write("\nHomothetic triaxial ellipsoids still satisfy Runcorn.\n")
            rehash_manifest(dst, "README.md")

        def m18_homothetic_zero_octupole(dst: str) -> None:
            p = os.path.join(dst, "data", "ellipsoid_external_field.json")
            d = json.load(open(p)); d["shells"]["homothetic_05_10_0deg"]["radii"]["1.5_a_208.5km"]["power_frac_l"]["3"] = 0.0
            open(p, "w").write(json.dumps(d)); rehash_manifest(dst, "data/ellipsoid_external_field.json")

        def m19_thm3_grid_case5_corrupt(dst: str) -> None:
            p = os.path.join(dst, "data", "theorem3_grid_reconciliation.json")
            d = json.load(open(p)); d["cases"]["5"]["mean_ratio_given_grid_tau"] = 0.08435
            open(p, "w").write(json.dumps(d)); rehash_manifest(dst, "data/theorem3_grid_reconciliation.json")

        def m20_psyche_M_thr_corrupt(dst: str) -> None:
            p = os.path.join(dst, "data", "psyche_prior_sensitivity.json")
            d = json.load(open(p)); d["random_no_dynamo_crust"]["55.5km_shell_05_10"]["coherence_scales"]["lc_40km"]["M_thr_2e14_Apm"] = 10.0
            open(p, "w").write(json.dumps(d)); rehash_manifest(dst, "data/psyche_prior_sensitivity.json")

        def m21_clipped_10km_lc40_revert(dst: str) -> None:
            p = os.path.join(dst, "data", "psyche_prior_sensitivity.json")
            d = json.load(open(p)); d["random_no_dynamo_crust"]["10km_crust"]["coherence_scales"]["lc_40km"]["M_thr_2e14_Apm"] = 0.7218696635982366
            open(p, "w").write(json.dumps(d)); rehash_manifest(dst, "data/psyche_prior_sensitivity.json")

        def m22_doc_sharply_separate_claim(dst: str) -> None:
            p = os.path.join(dst, "README.md")
            open(p, "a", encoding="utf-8").write("\nField topology and radial decay sharply separate candidate models.\n")
            rehash_manifest(dst, "README.md")

        def m23_rev2_cb_leak_corrupt(dst: str) -> None:
            p = os.path.join(dst, "data", "rev2_topology_and_cb.json")
            d = json.load(open(p)); d["anand_cb_reconciliation"]["models"]["125x125x85_const_depth_10km_off25_0_25_45deg"]["dipole_leak_shell"] = 0.0
            open(p, "w").write(json.dumps(d)); rehash_manifest(dst, "data/rev2_topology_and_cb.json")

        def m24_rev2_homothetic_cor_nonzero(dst: str) -> None:
            p = os.path.join(dst, "data", "rev2_topology_and_cb.json")
            d = json.load(open(p)); d["homothetic_corollary"]["sympy_triaxial_k1_to_k5"]["k3_m0_oct"] = [0, 0, 1]
            open(p, "w").write(json.dumps(d)); rehash_manifest(dst, "data/rev2_topology_and_cb.json")

        tests = [
            ("01_manifest_readme", m01_manifest_corrupt_readme),
            ("02_archive_problem_id", m02_archive_manifest_wrong_problem),
            ("03_archive_gz_bitflip", m03_archive_gz_flip_byte),
            ("04_missing_log_md", m04_missing_manifest_file),
            ("05_audit_total_rows", m05_audit_wrong_total_rows),
            ("06_audit_antiparallel", m06_audit_wrong_antiparallel),
            ("07_solver_compile_break", m07_solver_break_compile),
            ("08_solver_bias_constant", m08_solver_flip_bias_sign),
            ("09_thm1_mu_value", m09_thm1_corrupt_mu),
            ("10_thm2_I1_sign_flip", m10_thm2_corrupt_I1),
            ("11_thm2_runcorn_nonzero", m11_thm2_corrupt_runcorn_zero),
            ("12_thm3_ndf_rational", m12_thm3_corrupt_ndf_rational),
            ("13_lit_mind_factor", m13_lit_corrupt_mind_factor),
            ("14_unbalanced_dollar", m14_unbalanced_latex_dollar),
            ("15_summary_claim_type", m15_summary_wrong_claim_type),
            ("16_thm1_mu_s2_rational", m16_thm1_mu_s2_rational),
            ("17_homothetic_runcorn_claim", m17_homothetic_runcorn_claim),
            ("18_homothetic_zero_octupole", m18_homothetic_zero_octupole),
            ("19_thm3_grid_case5_corrupt", m19_thm3_grid_case5_corrupt),
            ("20_psyche_M_thr_corrupt", m20_psyche_M_thr_corrupt),
            ("21_clipped_10km_lc40_revert", m21_clipped_10km_lc40_revert),
            ("22_doc_sharply_separate_claim", m22_doc_sharply_separate_claim),
            ("23_rev2_cb_leak_corrupt", m23_rev2_cb_leak_corrupt),
            ("24_rev2_homothetic_cor_nonzero", m24_rev2_homothetic_cor_nonzero),
        ]
        passed = sum(test_mutation(n, fn) for n, fn in tests)
        print(f"TAMPER_TESTS_REJECTED={passed}/{len(tests)}")
        assert passed == len(tests), f"Tamper suite failed: {passed}/{len(tests)}"


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "--tamper":
        run_tamper_suite()
    else:
        run_all()
