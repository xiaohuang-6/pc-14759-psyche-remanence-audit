# PC-014759 Proof, Direct Ellipsoidal Field Analysis & Rigorous Audit Notes

## Scope Boundary (Partial Result) & Archive Provenance

This package addresses **PC-014759** (*Existence of remanent magnetization from an ancient internal core dynamo at asteroid (16) Psyche*) strictly as a **partial result**. It does **not** determine Psyche's actual remanent magnetic dipole moment or field topology, does **not** model present-day solar-wind plasma draping or hybrid kinetic effects, does **not** separate electromagnetic induction in Psyche's conducting interior from remanence, and does **not** substitute for in situ orbital magnetometer data from the NASA Psyche mission (arriving 2029). Those observational and plasma-physical components remain open.

**Provenance of `archive/solve.cpp` and `archive/results_0..3.json.gz`:** The archived code and 4 output shards (`16,384` rows) are **not** external observations or a third-party benchmark. They are an earlier internal synthetic screening baseline written and executed by **Xiao Huang (`xiaohuang-6`)** on December 18–19, 2026 during an exploratory multi-problem batch (`execute()` dispatches 6 problem IDs), using AI coding-assistant tooling (`OpenAI Codex` continuing from `Antigravity`'s problem shortlist; exact per-file generator logs for `solve.cpp` were not archived inside `archive/`).

What this work rigorously establishes are: (i) a **specific, conditional physical conclusion for (16) Psyche's remanent moment and field topology** quantifying dependence on assumed priors (coherence scale, magnetization intensity, crust thickness, constant-depth vs. homothetic geometry, and dipole tilt); (ii) a complete forensic audit, bit-exact 16,384-row replay, and portable ISO C++17 repair of `archive/solve.cpp`; (iii) **Theorems 1–3**, including direct 3D exterior magnetic-field evaluation on Psyche's `139 × 119 × 85.5 km` triaxial shape (proving that homothetic ellipsoidal shells cancel **only $\ell = 1$** while radiating nonzero higher multipoles dominated by $\ell = 3$) and an exact $\mu^2$-weighted anisotropic-covariance discrete-grid reconciliation across the archived cases; and (iv) **Theorem 4**, a programmatic quantitative audit directly from open-access primary sources (`PMC10049963`, `PMC13194380`, and `arXiv:2503.17311v2` / `10.1029/2025JE009219`).

---

## Physical Conclusions for (16) Psyche & Prior Sensitivity

Data certificate: `data/psyche_prior_sensitivity.json`.

1. **Prior sensitivity of dipole detection ($2 \times 10^{14}\,\mathrm{A\,m^2}$) with shell-clipped correlation domains (`rev-2`):** Under Weiss et al. (2023)'s bulk density (`3,400–4,100 kg m^-3`) and iron-meteorite specific NRM (`10^-4–10^-2 A m^2 kg^-1`), bulk volume magnetization spans **`0.34–41 A m^-1`** (straddled by the archive's `0.1–10 A m^-1` log-uniform prior). For a random, no-dynamo shell $\mathcal{S} = \{r_1 \le r \le r_2\}$ of thickness $t = r_2 - r_1$, the naive unclipped formula $V_{\mathrm{eff}} = \ell_c^3$ is **withdrawn** whenever $\ell_c$ approaches or exceeds $t$ (it assumed 40 km domains deep inside a 10 km shell). Clipping domains to the shell yields $\mathbb{E}[m_{\mathrm{net}}/M] = \sqrt{8/(3\pi)}\sqrt{V_{\mathrm{shell}}\,V_{\mathrm{eff}}(t,\ell_c)}$. As our **primary model** (exact analog of random-phase cubic domains clipped to a slab of thickness $t$, verified by exact SymPy integration for all $t/\ell_c$ and by 3D Monte Carlo clipped to the actual spherical shell to `<= 1.6%` in $V_{\mathrm{eff}}$):

$$V_{\mathrm{eff}}^{\mathrm{tile}}(t, \ell_c) = \ell_c^2\,L_{\mathrm{tile}}(t, \ell_c), \qquad L_{\mathrm{tile}}(t, \ell_c) = \begin{cases} t\!\left(1 - \dfrac{t}{3\ell_c}\right), & t \le \ell_c, \\[6pt] \ell_c\!\left(1 - \dfrac{\ell_c}{3t}\right), & t \ge \ell_c. \end{cases}$$

The primary clipped thresholds (with the unsplit columnar cap $V_{\mathrm{eff}}^{\mathrm{cap}} = \ell_c^2\min(t,\ell_c)$ and exact 3D spherical-shell isotropic correlation integrals — top-hat ball, Gaussian, and exponential normalized to $\int_{\mathbb{R}^3} C(d)\,d^3d = \ell_c^3$ — given in the final column for $2\times 10^{14}\,\mathrm{A\,m^2}$; flat-slab formulas certified at 95-dps Arb to `<= 3.69e-90` and matching exact spherical-shell top-hat quadrature to `<= 1.36%`) are:

| Crust model ($t$) | $\ell_c$ (km) | $\mathbb{E}[m/M]_{\mathrm{tile}}$ ($\mathrm{m^3}$) | $M_{\mathrm{thr}}(2\times 10^{14})$ | $M_{\mathrm{thr}}(2.66\times 10^{14}$, P3) | $M_{\mathrm{thr}}(1.253\times 10^{15}$, Orbit D) | $2\times 10^{14}$ bracket (`ball / cap / gauss / exp`) |
|---|---:|---:|---:|---:|---:|---|
| `10 km` crust | `10.0` | `2.828e13` | `7.073 A m^-1` | `9.407 A m^-1` | `44.311 A m^-1` | `6.594 / 5.775 / 6.988 / 7.846` |
| `10 km` crust | `13.32` | `3.994e13` | `5.007 A m^-1` | `6.659 A m^-1` | `31.369 A m^-1` | `4.523 / 4.336 / 4.899 / 5.608` |
| `10 km` crust | `40.0` | `1.326e14` | **`1.508 A m^-1`** | **`2.006 A m^-1`** | **`9.447 A m^-1`** | **`1.332 / 1.444 / 1.468 / 1.717`** |
| `40 km` crust | `10.0` | `5.738e13` | `3.486 A m^-1` | `4.637 A m^-1` | `21.842 A m^-1` | `3.443 / 3.338 / 3.484 / 3.582` |
| `40 km` crust | `40.0` | `3.914e14` | `0.511 A m^-1` | `0.680 A m^-1` | `3.201 A m^-1` | `0.478 / 0.417 / 0.507 / 0.570` |
| `55.5 km` shell (`[0.5,1]`) | `13.32` | `9.618e13` | `2.079 A m^-1` | `2.766 A m^-1` | `13.027 A m^-1` | `2.057 / 1.994 / 2.081 / 2.140` |
| `55.5 km` shell (`[0.5,1]`) | `40.0` | `4.549e14` | `0.440 A m^-1` | `0.585 A m^-1` | `2.755 A m^-1` | `0.423 / 0.383 / 0.441 / 0.483` |

*(Note: Archived `solve.cpp` cases `0, 4` on `t = 55.5 km` accept/reject whole unclipped cubes whose centers lie inside `[0.5, 1]`, so their `m/M` retains $V_{\mathrm{eff}} = \ell_c^3$, matching the unclipped columnar-cap column `1.994` and `0.383 A m^-1` within ~1%.)* Even after rigorous domain clipping (roughly doubling the `10 km, 40 km` thresholds from the withdrawn unclipped values), every detection threshold above lies **inside** `[0.34, 41] A m^-1` (except `M_thr(1.253e15) = 44.31 A m^-1` at `t = 10 km, l_c = 10 km`, just above `41 A m^-1`). Consequently, a measured dipole moment $> 2 \times 10^{14}\,\mathrm{A\,m^2}$ (or even $> 1.25\times 10^{15}\,\mathrm{A\,m^2}$ at `40 km` lateral coherence) is **not** diagnostic of an ancient core dynamo without independent constraints on domain coherence scale, bulk magnetization, crust geometry, and topology.

2. **Restricted topology & radial-decay diagnostics between Orbit D (`186.5 km`) $\to$ Orbit C (`301 km`) (`rev-2`):**
   - **End-member bracket:** Our two idealized core-dynamo geometries **bracket** the random-crust mean non-dipole power fraction:
     - *Homothetic `139×119×85.5 km` (`0.5–1.0`) ellipsoid (Theorem 2c):* $\ell = 1$ vanishes identically, giving **`ndf = 1.0000`** (`89.1%–90.9%` $\ell = 3$ at Orbit D, `98.4%–98.6%` at Orbit C; `0.547–8.912 nT` at Orbit D per $1\,\mathrm{A\,m^{-1}}$ RMS at $R_{\mathrm{eq}}$, decaying **`11.4–11.5×`** to Orbit C).
     - *Random domains (no dynamo, Theorem 3):* mean $F_{\mathrm{nd}}(r_1, r_2, r_{\mathrm{obs}})$ drops **`0.8439 → 0.4779`** (`10 km` crust), **`0.7760 → 0.4044`** (`40 km` crust), and **`0.7535 → 0.3802`** (`55.5 km` shell).
     - *Constant-depth outer crust (`10 km` / `40 km`, Theorem 2c):* leaks `1.47e14` / `8.63e14 A m^2` at $0^\circ$ ($M_{\mathrm{rms}}(R_{\mathrm{eq}}) = 1\,\mathrm{A\,m^{-1}}$), yielding **`ndf = 0.00085–0.0715`** at Orbit D (`4.21×` dipole drop to Orbit C).
   - **Why separation is NOT unconditional (shape degeneracy & realization scatter; `data/rev2_topology_and_cb.json`):** First, sweeping the inner boundary continuously via $R_{\mathrm{in}}(\alpha) = (1-\alpha)\lambda R_s + \alpha(R_s - d)$ matches the random-crust mean `ndf(Orbit D)` at small intermediate $\alpha$: for `10 km`, **`α* = 0.0179`** ($0^\circ$, giving `ndf(C) = 0.3909`, `B_D/B_C = 8.307`) or **`α* = 0.2107`** ($45^\circ$, `ndf(C) = 0.3970`, `B_D/B_C = 8.265`); for `40 km`, `α* = 0.0129` (`ndf(C) = 0.3102`, `B_D/B_C = 7.380`); matching `55.5 km` at `d = 40 km, 0°`, `α* = 0.0137` (`ndf(C) = 0.2841`, `B_D/B_C = 7.167`). In each case the intermediate dynamo's Orbit D→C amplitude ratio lies within **`0.08–0.20σ`** of the random-crust mean. Second, single random-crust realizations (`2,048` exact multipole draws, $l_{\max} = 12$) scatter widely:
     - `10 km, 13.32 km` ($N = 1{,}062$): `ndf(D) = 0.8460 ± 0.1048` (`q05–q95 = [0.648, 0.977]`, range `[0.361, 0.9997]`, `15.7% > 0.95`), `ndf(C) = 0.5234 ± 0.2095` (`[0.201, 0.883]`), `B_D/B_C = 8.05 ± 1.27` (`[6.22, 10.31]`). *(Similar for `10 km, 40 km`, $N = 96$: `ndf(D) = 0.8501 ± 0.1008`, `B_D/B_C = 8.06 ± 1.21`.)*
     - `55.5 km, 13.32 km` ($N = 2{,}305$): `ndf(D) = 0.7687 ± 0.1455` (`[0.500, 0.964]`, range `[0.250, 0.996]`), `ndf(C) = 0.4482 ± 0.2191` (`[0.139, 0.843]`), `B_D/B_C = 7.07 ± 1.16` (`[5.47, 9.10]`). *(Archived cases `0, 4` at $r_{\mathrm{obs}} = 1.5 R$: `ndf_std = 0.1039 / 0.1033`, range `[0.392, 1.009] / [0.364, 1.007]`, `m/M` CV `42.1% / 42.4%` vs. Maxwell-Boltzmann $\sqrt{3\pi/8-1} = 42.20\%$.)*
     Therefore, **field topology and two-orbit decay separate only the two extreme dynamo shell shapes (homothetic vs. constant-depth) or discriminate models *conditional on a known shell geometry***; they cannot unconditionally distinguish an internal core dynamo from random-crust magnetization when the magnetized-layer shape is unknown. *(Note: an inversion-symmetric centered dipolar dynamo generates only odd degrees $\ell = 1, 3, 5, \dots$, whereas random crusts and off-center dynamos also generate even $\ell = 2, 4, \dots$.)*
   - **Steady solar-wind induction (corrected Theorem 4):** At $B_{\mathrm{sw}} = 2\,\mathrm{nT}$, the perfectly conducting sphere upper bound is **`1.000e13 A m^2`** ($R = 100\,\mathrm{km}$) to **`1.368e13 A m^2`** ($R = 111\,\mathrm{km}$), producing only **`0.218–0.298 nT`** RMS at Orbit D and **`0.052–0.071 nT`** at Orbit C — roughly 15–20× below the magnetometer requirement (not ~2× as implied by Anand et al. 2026 Sec. 4.2's `10×` arithmetic error). At `100 Ω m`, the `10 km` crust diffusion time is **`1.257 s`** (not `>> 4.2 h`), so time-varying induction penetrates freely unless resistivity is $\lesssim 10^{-2}\,\Omega\,\mathrm{m}$.

---

## Archive Defect Audit & Portable Repair (`solve_fixed.cpp.gz`)

Replaying all 4 archived shards (`16,384` rows = `8` cases $\times$ `2,048` realizations, `81,920` floating-point observables) under the original `std::mt19937_64` seed `1000003 * 14759 + rep` reproduces every entry with zero non-finite values and maximum relative discrepancy:

- `durationMyr`: `4.652e-09`
- `M_Apm`: `4.730e-09`
- `moment_Am2`: `4.938e-09`
- `absCosTilt`: `4.885e-09`
- `nonDipoleFraction`: `4.968e-09`

All five bounds lie strictly below `5e-9`, the exact half-ULP rounding floor of `std::setprecision(9)`. Matched seeds share identical `durationMyr` and `M_Apm` across all 8 cases (max difference `0.0`). Eight defects are cataloged in `data/archive_audit.json` and fixed in `solve_fixed.cpp.gz` (`g++ 14.3.0 -O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror`):

1. **Non-portability:** `#include <bits/stdc++.h>` and POSIX `M_PI` replaced with standard ISO C++17 headers and `kPi`.
2. **Null-pointer UB:** `atoi(getenv("RUNS"))` crashes if `RUNS` is unset; guarded with explicit CLI/env parsing.
3. **Output truncation:** `setprecision(9)` upgraded to IEEE-754 round-trip `setprecision(17)`.
4. **Independent-phase sheared column/slab packing:** The triple loop draws a fresh `y`-offset for every `x` slab and a fresh `z`-offset for every `(x, y)` column. Cubes stay strictly disjoint (`overlap_frac = 0.0` across `4,096` reps at `dx = 0.36` and `512` reps at `dx = 0.12`), but faces shear non-conformally and inflate `std(volRatio)` by **29.4%** (`dx = 0.36`: `0.03865` vs `0.02987`) and **11.4%** (`dx = 0.12`: `0.00410` vs `0.00368`).
5. **Floating-point loop drift:** cumulative `x += dx` replaced with integer-indexed coordinates `-1.0 + x0 + ix * dx`.
6. **Missing numerical guards:** zero-norm vectors in `unit()`, singular displacements in `dip()`, and zero `tot` energy in `residual / tot` now throw explicitly.
7. **Unphysical `unit(dip(axis, u))` normalization (`a = 2`):** destroys radial $r^{-3}$ and angular $\sqrt{1+3\cos^2\theta}$ weights, breaking Runcorn's theorem and inverting the net dipole antiparallel to the magnetizing axis (Theorem 2). Fixed mode adds a `linear_dipole` TRM option ($\mathbf{M} \propto \mathbf{B}_{\mathrm{dip}}$).
8. **Sign erasure:** `abs(unit(net)[2])` discards the sign of the axial dipole component, masking the **100.00%** (`2,048/2,048`) antiparallel inversion in case `2` and **97.22%** (`1,991/2,048`) inversion in case `6`.

---

## Theorem 1 — Exact Alignment, Cooling-Volume, and Random-Walk Laws

Consider the archived model on the spherical shell $\mathcal{S} = \{ \mathbf{u} \in \mathbb{R}^3 : r_1 \le \|\mathbf{u}\| \le r_2 \}$ with $r_1 = 1/2$, $r_2 = 1$, Psyche mean radius $R = 111{,}000\,\mathrm{m}$, cooling duration $\tau \sim \mathrm{Unif}[20, 200]\,\mathrm{Myr}$, cooling law $t_{\mathrm{cool}}(r) = 800(1 - r)^2\,\mathrm{Myr}$, and log-uniform magnetization intensity $\log_{10} M \sim \mathrm{Unif}[-1, 1]$ ($M \in [0.1, 10]\,\mathrm{A\,m^{-1}}$).

### Part (a): Exact rational offset-sphere alignment factor and anisotropic covariance

In `solve.cpp`, each cell first draws an isotropic unit vector $\mathbf{u} \sim \mathrm{Unif}(S^2)$ and, if cooled ($t_{\mathrm{cool}} < \tau$) and biased ($a \ne 0$), updates $\mathbf{d} = (\mathbf{u} + \kappa \hat{\mathbf{a}}) / \|\mathbf{u} + \kappa \hat{\mathbf{a}}\|$ with $\kappa = 3/2$. Letting $t = \mathbf{u}\cdot\hat{\mathbf{a}} \sim \mathrm{Unif}[-1, 1]$ and substituting $s = \sqrt{1 + \kappa^2 + 2\kappa t}$ yields:

$$\mu_{S^2}(\kappa) = \begin{cases} \dfrac{2\kappa}{3}, & 0 \le \kappa \le 1, \\[8pt] 1 - \dfrac{1}{3\kappa^2}, & \kappa \ge 1. \end{cases}$$

At $\kappa = 3/2$:

$$\mu_{S^2}\!\left(\frac{3}{2}\right) = \frac{23}{27} \approx 0.85185185, \qquad \mathrm{Var}_{\mathrm{tot}}(\mathbf{d}) = 1 - \left(\frac{23}{27}\right)^2 = \frac{200}{729} \approx 0.27434842,$$

$$\mathbb{E}[d_\parallel^2] = \frac{23}{36} + \frac{25}{432}\ln 5 \approx 0.73202766.$$

Crucially for Theorem 3, the covariance tensor $\Sigma = \sigma_\parallel^2 \hat{\mathbf{a}}\hat{\mathbf{a}}^\top + \sigma_\perp^2 (I_3 - \hat{\mathbf{a}}\hat{\mathbf{a}}^\top)$ is strongly **anisotropic**:

$$\sigma_\parallel^2 = \mathbb{E}[d_\parallel^2] - \mu_{S^2}^2 \approx 0.00637581, \qquad \sigma_\perp^2 = \frac{1 - \mathbb{E}[d_\parallel^2]}{2} \approx 0.13398617, \qquad \frac{\sigma_\perp^2}{\sigma_\parallel^2} \approx 21.01.$$

*Remark (contrast with 3D projected normal):* Omitting the intermediate normalization onto $S^2$ yields $\mu_{\mathcal{N}}(\kappa) = (1 - \kappa^{-2})\operatorname{erf}(\kappa/\sqrt{2}) + \sqrt{2/\pi}\,e^{-\kappa^2/2}/\kappa$ (`0.65401546` at $\kappa = 3/2$), certified in `data/theorems_1_3_certs.json` against holomorphic 95-dps `python-flint` Arb/ACB quadrature (`max_quad_diff_ub = 6.173e-80`).

### Part (b): Exact cooling-volume law

Writing $u = \sqrt{\tau/800} \in [1/\sqrt{40}, 1/2]$ (density $p(u) = \frac{80}{9}u$), $f_V(u) = \frac{8}{7}(3u - 3u^2 + u^3)$ integrates to:

$$\mathbb{E}[f_V] = \frac{181}{210} - \frac{67\sqrt{10}}{5250} \approx 0.82154808, \qquad \mathrm{Std}(f_V) \approx 0.14283542, \qquad \mathbb{E}[V_c/R^3] \approx 3.01113097.$$

For aligned cases $a \in \{1, 3\}$, $\mathbb{E}[m_{\mathrm{net}}/M] \approx \frac{23}{27}\mathbb{E}[V_c] = 3.50802 \times 10^{15}\,\mathrm{m^3}$, matching archived case `1` (`3.49610e15`, `0.34%`) and case `3` (`3.49688e15`, `0.32%`). $P(m_{\mathrm{net}} > 2\times 10^{14}\,\mathrm{A\,m^2}) = 0.9999924$ (archived: `1.0000`).

### Part (c): Exact isotropic random-walk scaling ($a = 0$)

$$\mathbb{E}\!\left[\frac{m_{\mathrm{net}}}{M}\right] = \sqrt{\frac{8}{3\pi}}\sqrt{\mathbb{E}[N]}\,(dx\,R)^3 \propto (dx)^{3/2}, \qquad \frac{\mathbb{E}[m_{\mathrm{net}}/M]_{dx=0.36}}{\mathbb{E}[m_{\mathrm{net}}/M]_{dx=0.12}} = 3^{3/2} \approx 5.19615$$

(archived case `4` / `0`: **`5.16034`**, diff `0.69%`). Exact CLT detection probabilities match archived counts: `0.3284` vs `0.3354` (`dx = 0.12`) and `0.6857` vs `0.6807` (`dx = 0.36`).

---

## Theorem 2 — Runcorn's Theorem, Unit-Dipole Inversion & Direct 3D Ellipsoidal External Fields

### Part (a): Runcorn's Theorem (1975) for a concentric spherical shell

For a concentric spherical shell $r_1 \le r' \le r_2$ carrying linear remanent magnetization $\mathbf{M}(\mathbf{r}') = -\alpha \nabla' \Phi_{\mathrm{int}}(\mathbf{r}')$ from any internal harmonic source inside $r' < r_1$ (including off-center dipoles), each $(\ell, m)$ exterior multipole coefficient integrates to $[-\ell(k+1) + \ell(\ell+1)]\delta_{k\ell} = 0$ identically for all $k, \ell \ge 1$, so **$\mathbf{B}_{\mathrm{ext}}(\mathbf{r}) \equiv \mathbf{0}$ everywhere for $r > r_2$**. Verified symbolically for $\ell = 1..15$, via 3D quadrature for an off-center `(25, 0, 25) km` dipole inside a spherical `10 km` crust (dipole leak `4.439e-15`), and via direct 3D exterior field evaluation on the spherical shell control (`0.5–1.0 R_eq`, $B_{\mathrm{rms}} \le 2.752 \times 10^{-12}\,\mathrm{nT}$ across `168.37–301 km`).

### Part (b): Exact antiparallel inversion & multipole spectrum of `solve.cpp` case `a = 2`

Replacing $\mathbf{B}_{\mathrm{dip}}$ with its unit vector gives the strictly negative axial dipole integral:

$$I_1 = \int_0^1 \frac{3t^2 - 1}{\sqrt{1 + 3t^2}}\,dt = 1 - \frac{\sqrt{3}}{2}\ln\!\left(2 + \sqrt{3}\right) = -0.1405189944514195\ldots$$

(95-dps Arb error bound `5.188e-95`). Expected moment $\mu_{S^2}(3/2)|I_1|\mathbb{E}[V_c] = 4.92944 \times 10^{14}\,\mathrm{m^3}$ matches archived case `2` (`4.95048e14`, `0.43%`), directed **antiparallel** on `2,048/2,048` (`100.00%`) of case `2` and `1,991/2,048` (`97.22%`) of case `6`. Continuum odd-multipole spectrum at $r_c = 0.5, r_{\mathrm{obs}} = 1.5$ gives `NDF = 0.0007789658` (`0.00095139` $\tau$-averaged; direct 3D shell quadrature `0.0007789655`). On the fixed lattice at `dx = 0.12`, true `linear_dipole` TRM collapses to random-walk noise (`m/M = 1.189e14`, `ndf = 0.8441`, `signedAxisCos = -0.0110`), dropping **15.0×** from `dx = 0.36 → 0.09`.

### Part (c): Correction — Psyche's `139 × 119 × 85.5 km` homothetic ellipsoidal shell cancels ONLY $\ell = 1$ (does NOT satisfy full Runcorn's theorem)

> [!IMPORTANT]
> **Correction (rev-1):** An earlier revision stated that a homothetic triaxial ellipsoidal shell satisfies Runcorn's theorem. **That statement is withdrawn.** In a homothetic shell $\lambda R_s(\Omega') \le r' \le R_s(\Omega')$ magnetized linearly by a centered internal dipole $\mathbf{M}(\mathbf{r}') = M_0 (R_{\mathrm{eq}}/r')^3 (3(\hat{\mathbf{r}}'\cdot\hat{\mathbf{m}})\hat{\mathbf{r}}' - \hat{\mathbf{m}})$, the radial integral entering exterior multipole degree $\ell$ depends explicitly on $R_s(\Omega')^{\ell - 1}$ for $\ell \ge 2$:

$$I_\ell(\Omega') = \int_{\lambda R_s(\Omega')}^{R_s(\Omega')} r'^{\ell-2}\,dr' = \begin{cases} \ln(1/\lambda), & \ell = 1, \\[4pt] \dfrac{1 - \lambda^{\ell-1}}{\ell - 1} R_s(\Omega')^{\ell - 1}, & \ell \ge 2. \end{cases}$$

Thus $R_s(\Omega')$ cancels **exclusively for $\ell = 1$** (zero net dipole moment), whereas for **odd degrees $\ell = 3, 5, 7, \dots$** the factor $R_s(\Omega')^{\ell-1}$ couples with the $\ell_0 = 1$ dipole and yields a **strictly nonzero external magnetic field** ($\ell = 2$ vanishes by inversion symmetry).

**Direct 3D exterior field evaluation** (`data/ellipsoid_external_field.json`, Method B: `nr=24, nth=64, nph=96` Gauss-Legendre $\times$ trapezoidal volume quadrature of Biot-Savart/dipole kernel on `20×36 = 720` exterior observation points, Schmidt semi-normalized projection to $\ell_{\max} = 9$; cross-checked against independent Method A analytical-radial source multipole integration: max non-sphere $B_{\mathrm{rms}}$ rel err **`4.476e-04`** at `168.37 km`, quadrature convergence **`1.158e-08`** at `208.5 km`; normalized to $M_{\mathrm{rms}}(R_{\mathrm{eq}}) = 1\,\mathrm{A\,m^{-1}}$, $R_{\mathrm{eq}} = 112.247\,\mathrm{km}$):

| Shell geometry | Dip. leak | $B_{\mathrm{rms}}$ @ `186.5 km` | $B_{\mathrm{rms}}$ @ `208.5 km` (`1.5a`) | $B_{\mathrm{rms}}$ @ `301 km` | `ndf` @ `208.5 km` | $f_{\ell=3}$ / $f_{\ell=5}$ @ `208.5 km` |
|---|---:|---:|---:|---:|---:|---:|
| Sphere control (`0.5–1.0 R_eq`, $0^\circ$) | `4.66e-14` | `<= 2.75e-12 nT` | `<= 2.75e-12 nT` | `<= 2.75e-12 nT` | `0/0` (zero) | zero / zero |
| Homothetic (`0.5–1.0`, $0^\circ$) | `4.62e-14` | `0.54736 nT` | `0.30648 nT` | `0.04753 nT` | **`1.000000`** | `0.9310` / `0.0630` |
| Homothetic (`0.5–1.0`, $45^\circ$) | `9.13e-15` | `6.31369 nT` | `3.55011 nT` | `0.55307 nT` | **`1.000000`** | `0.9414` / `0.0556` |
| Homothetic (`0.5–1.0`, $90^\circ$ along $a$) | `2.63e-15` | `8.91211 nT` | `5.01125 nT` | `0.78072 nT` | **`1.000000`** | `0.9414` / `0.0556` |
| Const-depth `10 km` ($0^\circ$) | `0.10340` | `3.21433 nT` | `2.29845 nT` | `0.76339 nT` | `0.001844` | `0.00181` / `0.00003` |
| Const-depth `10 km` ($45^\circ$) | `0.08965` | `2.88795 nT` | `2.03378 nT` | `0.66451 nT` | `0.041713` | `0.03346` / `0.00739` |
| Const-depth `40 km` ($0^\circ$) | `0.20170` | `18.83657 nT` | `13.47331 nT` | `4.47662 nT` | `0.000851` | `0.00084` / `0.00001` |
| Const-depth `40 km` ($45^\circ$) | `0.17388` | `16.48683 nT` | `11.71973 nT` | `3.86635 nT` | `0.018623` | `0.01612` / `0.00232` |

The homothetic ellipsoidal shell thus cancels $\ell = 1$ identically (`|g1| <= 1.27e-9 nT` at Orbit D) yet radiates a **pure non-dipolar** field dominated by the **$\ell = 3$ octupole** (`89.1%–90.9%` at `186.5 km`, `93.1%–94.1%` at `208.5 km`, `98.4%–98.6%` at `301 km`), whose amplitude jumps **`16.3×`** when tilted from the short polar axis ($c = 85.5\,\mathrm{km}$) to the longest equatorial axis ($a = 139\,\mathrm{km}$). (Note: for the spherical control, `direct_ndf` is numerically `0/0` noise since both residual and total fields vanish to `<= 2.75e-12 nT`. Also note the normalization of the `Dip. leak` column: `0.10340` for constant-depth `10 km` at $0^\circ$ is `m_net / (M_rms(R_eq) V_shell)`, corresponding to **`0.07007` (`7.01%`)** relative to the actual shell-RMS magnetization $M_{\mathrm{rms,shell}} = 1.4757\,\mathrm{A\,m^{-1}}$.)

**Corollary (rev-2) — Exact $\ell = 1$ dipole cancellation for ANY internal harmonic source inside ANY homothetic triaxial ellipsoid, and reconciliation with Anand et al. (2026, Sec. 3.2) case CB:** Expanding any internal scalar potential into homogeneous multipoles $\Phi_{\mathrm{int}}(\mathbf{r}) = \sum_{k=1}^{\infty} \Phi_k(\mathbf{r})$ ($\Phi_k$ of degree $-k-1$) inside $\lambda R_s(\Omega) \le r \le R_s(\Omega)$ with $R_s(\Omega)^{-2} = \hat{r}_x^2/a^2 + \hat{r}_y^2/b^2 + \hat{r}_z^2/c^2$, the radial contribution to $\mathbf{m}_{\mathrm{net}} = -\alpha \int \nabla \Phi_{\mathrm{int}}\,dV$ is $\ln(1/\lambda)$ for $k=1$ and $\frac{\lambda^{1-k}-1}{k-1}(R_s^{-2})^{(k-1)/2}$ for $k \ge 2$. Even $k$ vanish by inversion parity; for odd $k \ge 3$, $(R_s^{-2})^{(k-1)/2}$ is a polynomial of degree $\le k - 1$ on $S^2$, strictly orthogonal to the degree-$(k+1)$ harmonic $\nabla \Phi_k$ (and for $k=1$, degree $0 < 2$). Hence **$\mathbf{m}_{\mathrm{net}} \equiv \mathbf{0}$ identically for every triaxial $(a,b,c)$ and every off-center internal dipole or higher multipole** — verified symbolically in SymPy with exact rational `S^2` monomial moments for $k = 1\text{–}5$ (`10/10` exact `[0,0,0]`, `data/rev2_topology_and_cb.json`), numerically to `<= 8.95e-17` for `(25,0,25) km` and `(30,0,20) km` off-center dipoles, and contrasted with an odd star-shape control $1 + 0.2 P_3(\cos\theta)$ where $k=1$ cancels (`-1.15e-17`) while $k=3$ leaks (`-5.44e-3`). *(Exterior $\ell \ge 3$ multipoles remain strictly nonzero.)*

This resolves the apparent discrepancy between our constant-depth `10 km` leak (`10.34%` of $M_{\mathrm{rms}}(R_{\mathrm{eq}})V_{\mathrm{shell}}$, or `7.01%` of $M_{\mathrm{rms,shell}}V_{\mathrm{shell}}$) and **Anand et al. (2026) Sec. 3.2 / Table 1 case CB** (`Q10 = -5e-4 nT`, `m_z = -7e9 A m^2`):
- Although `agu.tex` Sec. 2.4 describes CB as magnetizing "the outer 10 km crustal shell, identical in geometry to the WIM cases" on a `125 × 125 × 85 km` biaxial ellipsoid with $M_{\mathrm{CB}} = 10^{16}\,\mathrm{A\,m^2}$ tilted $45^\circ$ and offset to `(25, 0, 25) km`, direct inspection of their public repository (`https://github.com/hisenbug/16-Psyche`, Zenodo `10.5281/zenodo.15053355`, `postprocessing_matlab_code/rev.mlx` lines 90–91, 161) reveals that the WIM shell is actually **homothetic** (`a_e = [125; 125*0.9]; b_e = [85; 85*0.9];`, i.e., $\lambda = 0.9$: `12.5 km` equatorial, `8.5 km` polar thickness, $\chi_m = 4.0$). *(Note: `rev.mlx` contains the WIM post-processing loop at `n = 101`, `nr = 1`, not the standalone CB script.)*
- Under that **homothetic** $\lambda = 0.9$ geometry, our Corollary guarantees **exact continuum $\ell = 1$ cancellation** even for the offset `(25, 0, 25) km` dipole (`leak_shell = 6.47e-17`, while exterior `ndf = 1.0000`, `B_rms(Orbit D) = 1.046 nT` per $1\,\mathrm{A\,m^{-1}}$), and `rev.mlx`'s single-radial-layer uniform-$\theta$ discretization produces small **negative** $O(n^{-2})$ residuals: `-1.71e-2 nT` (`n=101`), `-4.26e-3 nT` (`n=201`), `-1.07e-3 nT` (`n=401`), `-2.66e-4 nT` (`n=801`), bracketing CB's `-5e-4 nT` / `-7e9 A m^2` even in sign.
- Conversely, **every** constant-`10 km` definition on `125 × 125 × 85 km` (at $\chi_m = 4, M_{\mathrm{CB}} = 10^{16}\,\mathrm{A\,m^2}$, offset `(25,0,25) km`, $45^\circ$) yields a large **positive** dipole: radial $R_s - 10\,\mathrm{km}$ gives **`+3.12e14 A m^2`** (`+22.78 nT`, `3.55%` shell-RMS leak, **`4.45 × 10^4×`** CB), inset `115×115×75` gives **`+3.36e14 A m^2`** (`+24.53 nT`), and exact surface-normal `10 km` gives **`+6.87e14 A m^2`** (`+50.24 nT`, **`9.82 × 10^4×`** CB). Thus it is **homothetic scaling** — not "moderate ellipticity" alone as phrased in Sec. 3.2 — that kills CB's dipole term.

---

## Theorem 3 — Exact Rational Non-Dipole Fraction & Discrete-Grid Reconciliation

For $N$ uncorrelated isotropic zero-mean dipoles uniformly distributed in $r' \in [r_1, r_2]$ and observed at $r_{\mathrm{obs}} > r_2$, averaging $\|\mathbf{B}\|^2 = 2m^2/\|\mathbf{x}-\mathbf{r}'\|^6$ yields an exact rational population non-dipole fraction independent of $N$ and $M$:

$$F_{\mathrm{nd}}(r_1, r_2, r_{\mathrm{obs}}) = 1 - \frac{r_{\mathrm{obs}}^{-6}}{\langle |\mathbf{x}-\mathbf{r}'|^{-6}\rangle_{\mathrm{shell}}}, \qquad F_{\mathrm{nd}}\!\left(\frac{1}{2}, 1, \frac{3}{2}\right) = \frac{2446859}{2894859} \approx 0.84524289$$

(250-term multipole sum error bound **`2.310e-84`**). Shell-thickness / orbital-radius sensitivity: `10%` crust at $r_{\mathrm{obs}} = 1.5$: `11387231/12497247 = 0.911179`; `[0.5, 1.0]` at Orbit D (`1.68`): `0.753494`; at Orbit C (`2.71`): `0.380596` (`0.380198` at exact `301/111`).

**Correction (rev-1) — reconciling cases `5, 6, 7` accurately without overclaiming:** The earlier naive additive table (`stoch_pred + det_grid_defect`) erred by `+14.2%` (case `5`) and `+13.3%` (case `7`) and lacked a combined prediction for case `6` (`-15.4%` / `-13.1%` below archived) for two reasons: (1) it added fractions instead of computing the exact $\mu^2$-weighted coherent+incoherent energy ratio $(\mu^2 R_{\mathrm{det}} + R_{\mathrm{flu}})/(\mu^2 T_{\mathrm{det}} + T_{\mathrm{flu}})$ on each realization's actual grid $\mathcal{G}$ and cooling radius $r_c(\tau)$ (full-shell `0.03567` also overestimates the $\tau$-averaged `det_ndf = 0.02764`/`0.02789`), and (2) it treated the cell-orientation covariance as isotropic rather than using the exact anisotropic tensor $\Sigma$ from Theorem 1(a) ($\sigma_\parallel^2 = 0.006376$, $\sigma_\perp^2 = 0.133986$, **`21.01×`** anisotropy).

Computing $\mathbb{E}[\mathbb{E}[\mathrm{res}|\mathcal{G},\tau]/\mathbb{E}[\mathrm{tot}|\mathcal{G},\tau]]$ analytically over the exact `2,048` legacy grids, cooling durations $\tau$, and `256` observation points per case (`data/theorem3_grid_reconciliation.json`):

| Case | Archived `ndf_mean ± SE` | Exact-grid pred. | Rel. diff | $z$-score | Old table pred. |
|---:|---:|---:|---:|---:|---:|
| 0 (`random, dx=0.12`) | `0.85334 ± 0.00230` | `0.84521` | `-0.95%` | `+3.54` | `0.84524` |
| 1 (`spin_aligned, dx=0.12`) | `0.00232 ± 0.00004` | `0.00233` | `+0.30%` | **`-0.19`** | `0.00231` |
| 2 (`unit_dipole, dx=0.12`) | `0.10112 ± 0.00147` | `0.09857` | `-2.52%` | **`+1.73`** | `0.10074` |
| 3 (`tilted_aligned, dx=0.12`) | `0.00234 ± 0.00004` | `0.00234` | `-0.03%` | **`+0.02`** | `0.00231` |
| 4 (`random, dx=0.36`) | `0.85487 ± 0.00228` | `0.84453` | `-1.21%` | `+4.53` | `0.84524` |
| 5 (`spin_aligned, dx=0.36`) | `0.07389 ± 0.00111` | **`0.07323`** | **`-0.90%`** | **`+0.60`** | `0.08435` (`+14.2%`) |
| 6 (`unit_dipole, dx=0.36`) | `0.69621 ± 0.00330` | **`0.68330`** | **`-1.85%`** | `+3.91` | none (`-15.4%/-13.1%`) |
| 7 (`tilted_aligned, dx=0.36`) | `0.07448 ± 0.00113` | **`0.07352`** | **`-1.29%`** | **`+0.85`** | `0.08435` (`+13.3%`) |

**Restricted, exact claim:** The discrete-grid $\mu^2$-weighted anisotropic-covariance formula **agrees within sampling error (`|z| <= 1.73`) for the 5 coherent-dominated cases (`1, 2, 3, 5, 7`)**, eliminating the `13%–14%` discrepancies in cases `5` and `7`. In the **3 fluctuation-dominated cases (`0, 4, 6`)**, where random dipole realizations drive substantial variance in the denominator $T$, the archived $\mathbb{E}[R/T]$ lies slightly above $\mathbb{E}[\mathbb{E}[R|\mathcal{G},\tau]/\mathbb{E}[T|\mathcal{G},\tau]]$ by **`+0.95%` to `+1.85%`** (`z = +3.54, +4.53, +3.91`), consistent with the positive within-realization ratio-of-random-variables Jensen shift; we do **not** claim zero-bias sampling-error equality for cases `0, 4, 6`.

---

## Theorem 4 — Primary-Source Quantitative Audit

All checks parse the open-access primary XML/LaTeX directly (`data/literature_audit.json`):

1. **Weiss et al. (2023), *Space Sci. Rev.* 219, 22 (`PMC10049963`):** bulk iron-meteorite volume magnetization `0.34–41 A m^-1`; Eq. (10) at $F = 4$ matches Anand et al. (2026) Eq. (`stand`) exactly (ratio `1.00000000000000`); `3` verbatim formula typos (`h_1^{0,i}` after Eq. 12, spurious `sqrt` in Eq. 13, Eq. 11 `\vec{r}`).
2. **Anand et al. (2026), *J. Geophys. Res. Planets* 131(3), e2025JE009219 (`arXiv:2503.17311v2`):** all `18` Table 1 rows satisfy $Q_{10} = (\mu_0/4\pi)m_z/a^3$ at $a = 111\,\mathrm{km}$ (`max |diff| = 0.004651 nT`); `P2` `Q20 = -3.10` vs `P4,P6,P8 = ±3.01 nT` (`0.09 nT` asymmetry explaining `PA = -0.01 nT`); `r_M(P3, 2.66e14) = 127.06 km`, `M_req(213 km) = 1.253e15`, `M_req(301 km) = 3.536e15 A m^2`; **`7` verbatim findings** including:
   - `agu.tex` line 434: exact **`10×`** error in $M_{\mathrm{ind}} = 2\pi R^3 B_{\mathrm{sw}}/\mu_0$ (**`1.000e13`** at $R = 100\,\mathrm{km}, B_{\mathrm{sw}} = 2\,\mathrm{nT}$, `1.368e13` at $111\,\mathrm{km}$, not `~10^{14} A m^2`).
   - `si_template_2019.tex` line 267 (Text S2): `10 km` crust $\tau_{\mathrm{diff}} = \mu_0 \sigma L^2 = \mathbf{1.257\,\mathrm{s}}$ at `100 Ω m` (4 orders of magnitude below `>> 4.2 h = 15,120 s`).
   - `si_template_2019.tex` line 255 (`eqn:V`): `a^{n+1}/r` instead of `(a/r)^{n+1}`; plus `4` minor wording/typo findings (`inverted_ratio`, `Psych's`, `Table}`, `quadruple moment`).
3. **Mittelholz (2025), *Surv. Geophys.* 47(3), 619–675 (`PMC13194380`):** inspected directly (`4` Psyche mentions), confirming induction-separation context ahead of Psyche's 2029 arrival.
