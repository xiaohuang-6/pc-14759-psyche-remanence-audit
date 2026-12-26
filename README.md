# PC-014759 — Asteroid (16) Psyche Remanent Magnetization Audit & Exact Shell Theorems

This repository contains a **partial result** for OpenRSI Physics Commons problem **PC-014759** (*Existence of remanent magnetization from an ancient internal core dynamo at asteroid (16) Psyche*). It does **not** solve the open observational question of whether (16) Psyche possesses remanent magnetization from an ancient core dynamo (in situ magnetometer data, solar-wind plasma draping, and electromagnetic induction separation remain open ahead of the 2029 orbital arrival).

## Contents

- `archive/`: verbatim archived `solve.cpp`, `README.md`, `problem.json`, and lossless `gzip -9 -n` copies of `results_0..3.json` (`16,384` total rows across 8 control cases), SHA-256 indexed in `data/archive_manifest.json`. Original batch script and scheduler logs are omitted to avoid publishing cluster metadata; original build flags were `g++ -O3 -march=znver3 -std=c++17 -fopenmp solve.cpp -o solve`.
- `solve_fixed.cpp.gz`: portable ISO C++17 repair compiling cleanly with `g++ -O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror` (optional `#ifdef _OPENMP`). Supports `selftest`, bit-exact `legacy` replay at 17-digit precision, rigid shifted cubic-lattice `fixed` mode (with `linear_dipole` Runcorn TRM option), and `grid_audit`.
- `proof.md`: complete derivations and proofs of Theorems 1–4 plus the explicit partial-result boundary.
- `data/`: compact JSON certificates (`archive_manifest.json`, `archive_audit.json`, `theorems_1_3_certs.json`, `runcorn_and_ellipsoid.json`, `literature_audit.json`).
- `verify.py` / `verify.sh`: self-contained deterministic verifier (6 gates + `--tamper` suite of `16` independent mutations).
- `check_output.txt`, `summary.json`, `manifest.json`, `log.md`, `trace/events.jsonl`.

## Key Findings

1. **Full 16,384-row archive audit & portable repair:** Bit-exact replay matches all `81,920` floats to `max_rel <= 4.968e-09` (exact `setprecision(9)` floor, zero non-finite entries). Catalogs 8 defects including a sheared independent-phase column/slab packing (zero cube overlap, **29.4%** higher `std(volRatio)` at `dx = 0.36`, **11.4%** at `dx = 0.12`), null-pointer `getenv("RUNS")` UB, non-portable `<bits/stdc++.h>`, and masked antiparallel sign flips.
2. **Theorem 1 (exact rational alignment, cooling-volume & CLT laws):** Proves $\mu_{S^2}(3/2) = 23/27$ (`Var = 200/729`), $\mathbb{E}[f_V] = 181/210 - 67\sqrt{10}/5250 \approx 0.82155$, and random-walk ratio $3^{3/2} = 5.19615$ (archived `5.16034`). Reconciles `m/M` to `0.32%–0.43%` and `P(> 2e14 A m^2)` to `< 0.8` pp across cases.
3. **Theorem 2 (Runcorn's theorem vs. unit-dipole inversion & ellipsoid escape):** Proves Runcorn's theorem identically for $\ell = 1..15$ (and off-center dipoles in concentric spheres), shows `solve.cpp`'s `unit(dip(axis, u))` creates an antiparallel dipole with exact factor $I_1 = 1 - (\sqrt{3}/2)\ln(2+\sqrt{3}) \approx -0.140519$ (`100.00%` flipped in case `2`, `97.22%` in case `6`), fixes continuum `unit_dipole` NDF at `0.0007790` (`0.000951` $\tau$-averaged), and demonstrates that homothetic triaxial ellipsoids still satisfy Runcorn (`leak = 1.165e-14`) whereas constant-depth `10 km`/`40 km` crusts on Psyche's `139×119×85.5 km` shape leak `10.34%`/`20.17%`.
4. **Theorem 3 (exact rational non-dipole fraction):** Proves $F_{\mathrm{nd}}(1/2, 1, 3/2) = 2446859/2894859 \approx 0.845243$ (multipole series agreement `<= 2.310e-84`) and reconciles all 8 archived cases quantitatively with `mu_S2 = 23/27` plus deterministic grid defects.
5. **Theorem 4 (primary-source audit):** Checks all `18` rows of Anand et al. (2026) Table 1 (`max |Q10 diff| = 0.004651 nT`), catches an exact **10×** error in $M_{\mathrm{ind}}$ (`1.000e13` vs `~10^14 A m^2`), a `0.09 nT` `P2` `Q20` symmetry discrepancy (`-3.10` vs `±3.01`), a 4-order-of-magnitude SI Text S2 $\tau_{\mathrm{diff}}$ contradiction (`1.257 s` vs `>> 4.2 h`), `eqn:V`'s wrong `r` exponent, and `3` verbatim formula typos in Weiss et al. (2023) (`h_1^{0,i}`, spurious `sqrt` in Eq. 13, Eq. 11 `\vec{r}`).

## Quick Reproduction

Requires `g++` (C++17), Python 3.10+, `numpy`, `sympy`, and `python-flint`.

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
PYTHONDONTWRITEBYTECODE=1 python3 -B verify.py --tamper
```
