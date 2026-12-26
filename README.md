# PC-014759 — Asteroid (16) Psyche Remanent Magnetization Audit, Exact Shell Theorems & Ellipsoidal Field Topology

This repository contains a **partial result** for OpenRSI Physics Commons problem **PC-014759** (*Existence of remanent magnetization from an ancient internal core dynamo at asteroid (16) Psyche*). It does **not** solve the open observational question of whether (16) Psyche actually possesses remanent magnetization from an ancient core dynamo (in situ magnetometer data, solar-wind plasma draping, and electromagnetic induction separation remain open ahead of the 2029 orbital arrival).

## Physical Conclusion for (16) Psyche & Prior Sensitivity

Combining Theorems 1–4 with direct 3D exterior magnetic-field calculations on Psyche's `139 × 119 × 85.5 km` triaxial shape and primary-source constraints (`PMC10049963`, `PMC13194380`, `arXiv:2503.17311v2`), this work establishes a concrete, conditional finding about Psyche's remanent moment and field topology:

1. **Dipole amplitude alone is prior-dominated across > 2 orders of magnitude and cannot separate dynamo vs. non-dynamo origins.** Over the iron-meteorite-straddling magnetization prior (`0.1–10 A m^-1`, vs. Weiss et al. 2023 bulk range `0.34–41 A m^-1`), a purely **random, no-dynamo** crust reaches the `2 × 10^14 A m^2` magnetometer requirement at just `M_thr = 0.72 A m^-1` (`10 km` crust) or `0.38–0.42 A m^-1` (`40–55.5 km` shell) for `40 km` coherence (exceeding it in `33.5%` of archived draws at `13.3 km` coherence and `68.1%` at `40.0 km`), and even reaches the `1.25 × 10^15 A m^2` Orbit D standoff moment at `2.4–4.5 A m^-1` (`40 km` coherence). Conversely, a **linearly core-dynamo-imprinted spherical shell** cancels identically (Runcorn's theorem).
2. **Psyche's triaxial shape breaks Runcorn's zero-external-field theorem in two distinct ways** (direct 3D exterior field evaluation vs. spherical-shell control `<= 2.75e-12 nT`, `M_rms(R_eq) = 1 A m^-1`):
   - **Homothetic `0.5–1.0` ellipsoidal shell** (does **not** satisfy full Runcorn's theorem): only the **net dipole ($\ell = 1$) cancels** (`leak <= 4.62e-14`), leaving a **100% non-dipolar** external field (`ndf = 1.000000`, `89.1%–94.1%` **$\ell = 3$ octupole** at `186.5–208.5 km`, `98.4%–98.6%` at `301 km`) whose RMS amplitude varies **`16.3×`** with dynamo dipole tilt (`0.547 nT` at $0^\circ$ vs. `6.314 nT` at $45^\circ$ vs. `8.912 nT` at $90^\circ$ along $a=139\,\mathrm{km}$ at Orbit D `186.5 km`, decaying `11.4–11.5×` to Orbit C `301 km`).
   - **Constant-depth outer crust (`10 km` / `40 km`)**: breaks $\ell = 1$ cancellation too, leaking **`10.34%` / `20.17%`** of a uniform shell's dipole (`1.47e14` / `8.63e14 A m^2` at $0^\circ$, `M_rms = 1 A m^-1`; `3.21 / 18.84 nT` at Orbit D, `4.21×` dipole drop to Orbit C).
3. **Sharper radial-decay & induction-separation diagnostics:** Exact Theorem 3 random-crust non-dipole power fraction drops from **`75.3%–84.4%`** at Orbit D (`186.5 km`) to **`38.0%–47.8%`** at Orbit C (`301 km`) depending on crust thickness (`55.5–10 km`), sharply distinct from both homothetic-dynamo octupole dominance (`ndf = 1.000`, `~11.4×` Orbit D→C decay) and constant-depth-dynamo dipole dominance (`ndf = 0.0013–0.072`). Correcting Anand et al. (2026) Sec. 4.2's **10×** error lowers the steady `2 nT` induced-dipole bound to **`1.00–1.37 × 10^13 A m^2`** (`0.22–0.30 nT` at Orbit D, `0.05–0.07 nT` at Orbit C), ~15–20× below the magnetometer requirement, while SI Text S2's `10 km` crust diffusion time at `100 Ω m` is **`1.257 s`** (not `>> 4.2 h`).

## Provenance of `archive/solve.cpp` and `archive/results_0..3.json.gz`

`archive/solve.cpp` and its four output shards (`archive/results_0..3.json.gz`, `16,384` rows) are **not** external data or a published benchmark. They come from an earlier internal synthetic screening batch written and executed by **Xiao Huang (`xiaohuang-6`)** on December 18–19, 2026 across multiple Physics Commons problems (notice `execute()` dispatches 6 problem IDs), using AI coding-assistant tooling in the project's Dec 18–19 workflow (`OpenAI Codex` continuing from `Antigravity`'s problem shortlist; exact per-file tool/session metadata for `solve.cpp` was not archived inside `archive/`). Original batch script and scheduler logs are omitted to avoid publishing cluster metadata; original build flags were `g++ -O3 -march=znver3 -std=c++17 -fopenmp solve.cpp -o solve`.

## Contents

- `archive/`: verbatim archived `solve.cpp`, `README.md`, `problem.json`, and lossless `gzip -9 -n` copies of `results_0..3.json` (`16,384` rows, 8 cases), SHA-256 indexed in `data/archive_manifest.json`.
- `solve_fixed.cpp.gz`: portable ISO C++17 repair compiling cleanly with `g++ -O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror` (optional `#ifdef _OPENMP`).
- `proof.md`: complete derivations and proofs of Theorems 1–4, direct 3D ellipsoidal-field analysis, exact Theorem 3 discrete-grid reconciliation, and Psyche prior-sensitivity conclusions.
- `data/`: compact JSON certificates (`archive_manifest.json`, `archive_audit.json`, `theorems_1_3_certs.json`, `runcorn_and_ellipsoid.json`, `ellipsoid_external_field.json`, `theorem3_grid_reconciliation.json`, `psyche_prior_sensitivity.json`, `literature_audit.json`).
- `verify.py` / `verify.sh`: self-contained deterministic verifier (6 gates + `--tamper` suite of `20` independent mutations, including anti-regression checks on the homothetic-ellipsoid claim and Theorem 3 discrete-grid values).
- `check_output.txt`, `summary.json`, `manifest.json`, `log.md`, `trace/events.jsonl`.

## Key Audit & Theorem Summary

1. **Archive audit & repair:** Bit-exact replay matches all `81,920` floats to `max_rel <= 4.968e-09` (zero non-finite entries). Fixes 8 defects including sheared independent-phase column/slab packing (`overlap_frac = 0.0`, `+29.4%` `std(volRatio)` at `dx = 0.36`, `+11.4%` at `dx = 0.12`), null-pointer `getenv("RUNS")` UB, `<bits/stdc++.h>`, and masked antiparallel sign flips.
2. **Theorem 1 (exact alignment, cooling-volume & CLT laws):** $\mu_{S^2}(3/2) = 23/27$ (`Var = 200/729`; anisotropic $\sigma_\parallel^2 = 0.006376$, $\sigma_\perp^2 = 0.133986$, **`21.01×`** ratio), $\mathbb{E}[f_V] = 181/210 - 67\sqrt{10}/5250 \approx 0.82155$, random-walk ratio $3^{3/2} = 5.19615$ (archived `5.16034`).
3. **Theorem 2 (Runcorn's theorem, `unit_dipole` inversion & direct 3D ellipsoid field):** Full Runcorn cancellation holds for concentric spherical shells (incl. off-center dipoles, leak `<= 8.544e-15`, direct `B_rms <= 2.752e-12 nT`), fails for `solve.cpp`'s `unit(dip)` ($I_1 = 1 - (\sqrt{3}/2)\ln(2+\sqrt{3}) \approx -0.140519$, `100.00%` flipped in case `2`, `97.22%` in case `6`), and **fails for full external-field cancellation on Psyche's homothetic `139×119×85.5 km` ellipsoidal shell** (only $\ell = 1$ cancels; $\ell = 3$ octupole carries `89.1%–98.6%` of exterior power).
4. **Theorem 3 (exact rational NDF & discrete-grid reconciliation):** $F_{\mathrm{nd}}(1/2, 1, 3/2) = 2446859/2894859 \approx 0.845243$ (multipole agreement `<= 2.310e-84`). The previous naive additive table had `+13.3%` to `+14.2%` errors in cases `5, 7` and omitted case `6`. Replacing it with the exact $\mu^2$-weighted coherent+incoherent ratio using the true anisotropic covariance ($\sigma_\perp^2/\sigma_\parallel^2 = 21.01$) on each realization's actual grid and $\tau$ agrees **within sampling error (`|z| <= 1.73`) for cases `1, 2, 3, 5, 7`** (`5`: `0.07323` vs `0.07389 ± 0.00111`; `7`: `0.07352` vs `0.07448 ± 0.00113`), while reducing case `6` to `-1.85%` (`0.68330` vs `0.69621 ± 0.00330`) and leaving a small `+0.95%` to `+1.85%` (`z = +3.54, +4.53, +3.91`) within-realization Jensen shift in the three fluctuation-dominated cases `0, 4, 6`.
5. **Theorem 4 (primary-source audit):** All `18` rows of Anand et al. (2026) Table 1 verified (`max |Q10 diff| = 0.004651 nT`); flags `10×` $M_{\mathrm{ind}}$ error (`1.000e13` vs `~10^14 A m^2`), `0.09 nT` `P2` `Q20` asymmetry, `1.257 s` vs `>> 4.2 h` SI Text S2 $\tau_{\mathrm{diff}}$ contradiction, SI `eqn:V` `r` exponent, and `3` Weiss et al. (2023) formula typos.

## Quick Reproduction

Requires `g++` (C++17), Python 3.10+, `numpy`, `sympy`, and `python-flint`.

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
PYTHONDONTWRITEBYTECODE=1 python3 -B verify.py --tamper
```
