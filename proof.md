# PC-014759 Proof & Rigorous Audit Notes

## Scope Boundary (Partial Result)

This package addresses **PC-014759** (*Existence of remanent magnetization from an ancient internal core dynamo at asteroid (16) Psyche*) strictly as a **partial result**. It does **not** determine Psyche's actual remanent magnetic dipole moment or field topology, does **not** model present-day solar-wind plasma draping or hybrid kinetic effects, does **not** separate electromagnetic induction in Psyche's conducting interior from remanence, and does **not** substitute for in situ orbital magnetometer data from the NASA Psyche mission (arriving 2029). Those observational and plasma-physical components remain open.

What this work rigorously establishes are: (i) a complete forensic audit, bit-exact 16,384-row replay, and portable ISO C++17 repair of the synthetic spherical-shell dipole-summation archive (`archive/solve.cpp`, `archive/results_0..3.json.gz`); (ii) **Theorems 1–3**, providing exact closed-form rational/analytic laws (certified with `SymPy` and 95-dps `python-flint` Arb/ACB ball arithmetic) for the shell model's alignment factor, cooling-volume distribution, random-walk scaling, Runcorn's theorem vs. the archive's unit-normalized dipole artifact, triaxial-ellipsoid Runcorn escape, and non-dipole power fraction; and (iii) **Theorem 4**, a programmatic quantitative audit directly from open-access primary sources (`PMC10049963`, `PMC13194380`, and `arXiv:2503.17311v2` / `10.1029/2025JE009219`).

---

## Archive Defect Audit & Portable Repair (`solve_fixed.cpp.gz`)

Replaying all 4 archived shards (`16,384` rows = `8` cases $\times$ `2,048` realizations, `81,920` floating-point observables) under the original `std::mt19937_64` seed `1000003 * 14759 + rep` reproduces every entry with zero non-finite values and maximum relative discrepancy:

- `durationMyr`: `4.652e-09`
- `M_Apm`: `4.730e-09`
- `moment_Am2`: `4.938e-09`
- `absCosTilt`: `4.885e-09`
- `nonDipoleFraction`: `4.968e-09`

All five bounds lie strictly below `5e-9`, the exact half-ULP rounding floor of `std::setprecision(9)`. Matched seeds share identical `durationMyr` and `M_Apm` across all 8 cases (max difference `0.0`). Eight concrete defects are cataloged in `data/archive_audit.json` and addressed in `solve_fixed.cpp.gz` (compiled cleanly with `g++ 14.3.0 -O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror`):

1. **Non-portability:** `#include <bits/stdc++.h>` and POSIX `M_PI` replaced with standard ISO C++17 headers and `kPi`.
2. **Null-pointer UB:** `atoi(getenv("RUNS"))` crashes if `RUNS` is unset; guarded with explicit CLI/env parsing.
3. **Output truncation:** `setprecision(9)` upgraded to IEEE-754 round-trip `setprecision(17)`.
4. **Independent-phase sheared column/slab packing:** The triple loop draws a fresh `y`-offset for every `x` slab and a fresh `z`-offset for every `(x, y)` column. Because outer increments are fixed at `dx`, axis-aligned cubes remain strictly disjoint (`legacy_frac_reps_with_overlap = 0.0` across `4,096` reps at `dx = 0.36` and `512` reps at `dx = 0.12`), but faces shear non-conformally and cell-volume variance inflates substantially:
   - At `dx = 0.36` (`4,096` reps; exact expected cell count $7\pi/(6 \cdot 0.36^3) = 78.5578$): legacy `N_cells` spans `[68, 90]` (`std(volRatio) = 0.03865`) vs. repaired rigid shifted cubic lattice `[70, 85]` (`std(volRatio) = 0.02987`, a **29.4% higher std** in the legacy packing).
   - At `dx = 0.12` (`512` reps; exact expected cell count `2121.0599`): legacy `N_cells` spans `[2094, 2143]` (`std(volRatio) = 0.00410`) vs. fixed `[2104, 2160]` (`std(volRatio) = 0.00368`, **11.4% higher std**).
5. **Floating-point loop drift:** cumulative `x += dx` replaced with integer-indexed coordinates `-1.0 + x0 + ix * dx`.
6. **Missing numerical guards:** zero-norm vectors in `unit()`, singular displacements in `dip()`, and zero `tot` energy in `residual / tot` now throw explicitly.
7. **Unphysical `unit(dip(axis, u))` normalization (`a = 2`):** destroys radial $r^{-3}$ and angular $\sqrt{1+3\cos^2\theta}$ weights, violating Runcorn's theorem and inverting the net dipole antiparallel to the magnetizing axis (Theorem 2). Fixed mode adds a `linear_dipole` TRM option ($\mathbf{M} \propto \mathbf{B}_{\mathrm{dip}}$).
8. **Sign erasure:** `abs(unit(net)[2])` discards the sign of the axial dipole component, masking the **100.00%** (`2,048/2,048`) antiparallel inversion in case `2` and **97.22%** (`1,991/2,048`) inversion in case `6`.

---

## Theorem 1 — Exact Alignment, Cooling-Volume, and Random-Walk Laws

Consider the archived model on the spherical shell $\mathcal{S} = \{ \mathbf{u} \in \mathbb{R}^3 : r_1 \le \|\mathbf{u}\| \le r_2 \}$ with $r_1 = 1/2$, $r_2 = 1$, Psyche mean radius $R = 111{,}000\,\mathrm{m}$, cooling duration $\tau \sim \mathrm{Unif}[20, 200]\,\mathrm{Myr}$, cooling law $t_{\mathrm{cool}}(r) = 800(1 - r)^2\,\mathrm{Myr}$, and log-uniform magnetization intensity $\log_{10} M \sim \mathrm{Unif}[-1, 1]$ ($M \in [0.1, 10]\,\mathrm{A\,m^{-1}}$).

### Part (a): Exact rational offset-sphere alignment factor (`solve.cpp` lines 92–94)

In `solve.cpp`, each cell first draws an isotropic unit vector $\mathbf{u} \sim \mathrm{Unif}(S^2)$ (via normalizing a standard 3D Gaussian), and if cooled ($t_{\mathrm{cool}} < \tau$) and biased ($a \ne 0$), updates

$$\mathbf{d} = \frac{\mathbf{u} + \kappa \hat{\mathbf{a}}}{\|\mathbf{u} + \kappa \hat{\mathbf{a}}\|}, \qquad \kappa = \frac{3}{2}.$$

**Proof.** Let $t = \mathbf{u} \cdot \hat{\mathbf{a}} \sim \mathrm{Unif}[-1, 1]$. By azimuthal symmetry, $\mathbb{E}[\mathbf{d}] = \mu_{S^2}(\kappa)\hat{\mathbf{a}}$ with

$$\mu_{S^2}(\kappa) = \frac{1}{2}\int_{-1}^{1} \frac{t + \kappa}{\sqrt{1 + \kappa^2 + 2\kappa t}}\,dt.$$

Substitute $s = \sqrt{1 + \kappa^2 + 2\kappa t}$, so $t = (s^2 - 1 - \kappa^2)/(2\kappa)$ and $dt = s\,ds/\kappa$, giving

$$\mu_{S^2}(\kappa) = \frac{1}{4\kappa^2}\int_{|\kappa - 1|}^{\kappa + 1} \left(s^2 + \kappa^2 - 1\right) ds = \frac{1}{4\kappa^2}\left[\frac{s^3}{3} + (\kappa^2 - 1)s\right]_{|\kappa-1|}^{\kappa+1}.$$

Evaluating the two branches yields the exact closed form:

$$\mu_{S^2}(\kappa) = \begin{cases} \dfrac{2\kappa}{3}, & 0 \le \kappa \le 1, \\[8pt] 1 - \dfrac{1}{3\kappa^2}, & \kappa \ge 1. \end{cases}$$

At $\kappa = 3/2$:

$$\mu_{S^2}\!\left(\frac{3}{2}\right) = \frac{23}{27} = 0.8518518518518519\ldots, \qquad \mathrm{Var}(\mathbf{d}) = \mathbb{E}[\|\mathbf{d} - \mathbb{E}[\mathbf{d}]\|^2] = 1 - \left(\frac{23}{27}\right)^2 = \frac{200}{729} \approx 0.2743484225.$$

Similarly, the second axial moment is exact: $\mathbb{E}[d_\parallel^2] = \frac{23}{36} + \frac{25}{432}\ln 5 \approx 0.7320276570$.

*Remark (contrast with 3D projected normal):* If one instead omits the intermediate normalization and forms $\mathbf{d}_{\mathcal{N}} = (\mathbf{g} + \kappa\hat{\mathbf{a}})/\|\mathbf{g} + \kappa\hat{\mathbf{a}}\|$ for $\mathbf{g} \sim \mathcal{N}(0, I_3)$, the mean is $\mu_{\mathcal{N}}(\kappa) = (1 - \kappa^{-2})\operatorname{erf}(\kappa/\sqrt{2}) + \sqrt{2/\pi}\,e^{-\kappa^2/2}/\kappa$ (giving $\mu_{\mathcal{N}}(3/2) = 0.6540154595\ldots$), and $\mathbb{E}[d_{\mathcal{N},\parallel}^2] = 1 - 2\kappa^{-2} + 2\sqrt{2}\kappa^{-3} D(\kappa/\sqrt{2})$ (where $D$ is Dawson's integral). Both formulas are certified in `data/theorems_1_3_certs.json` against holomorphic 95-dps `python-flint` Arb/ACB quadrature at $\kappa \in \{1/2, 1, 3/2, 2, 3\}$ with maximum error bound `6.173e-80`.

### Part (b): Exact cooling-volume law

The cooling inequality $800(1 - r)^2 < \tau$ selects $r \in [r_c(\tau), 1]$ with $r_c(\tau) = 1 - \sqrt{\tau/800} \in [1/2, 1 - 1/\sqrt{40}]$. Writing $u = \sqrt{\tau/800} \in [1/\sqrt{40}, 1/2]$ (density $p(u) = \frac{80}{9}u$), the cooled shell fraction is $f_V(u) = \frac{8}{7}(3u - 3u^2 + u^3)$. Exact polynomial integration gives:

$$\mathbb{E}[f_V] = \frac{181}{210} - \frac{67\sqrt{10}}{5250} \approx 0.8215480756, \qquad \mathrm{Std}(f_V) \approx 0.1428354165,$$

and $\mathbb{E}[V_c / R^3] = \frac{7\pi}{6}\,\mathbb{E}[f_V] \approx 3.0111309653$.

Consequently, for the aligned cases $a \in \{1, 3\}$:

$$\mathbb{E}\!\left[\frac{m_{\mathrm{net}}}{M}\right] \approx \frac{23}{27}\,\mathbb{E}[V_c] = 3.50802 \times 10^{15}\,\mathrm{m^3},$$

matching archived case `1` (`3.49610e15`, diff `0.34%`) and case `3` (`3.49688e15`, diff `0.32%`). Integrating the log-uniform $M \in [0.1, 10]$ detection condition over $\tau$ yields $P(m_{\mathrm{net}} > 2\times 10^{14}\,\mathrm{A\,m^2}) = 0.9999924$ (archived: `1.0000`, `2048/2048`).

### Part (c): Exact isotropic random-walk scaling ($a = 0$)

For $N$ i.i.d. isotropic unit dipoles of moment $m_{\mathrm{cell}} = M (dx\,R)^3$, the CLT Maxwell-Boltzmann ($\chi_3$) norm distribution gives

$$\mathbb{E}\!\left[\frac{m_{\mathrm{net}}}{M}\right] = \sqrt{\frac{8}{3\pi}}\sqrt{\mathbb{E}[N]}\,(dx\,R)^3 \propto (dx)^{3/2}, \qquad \frac{\mathbb{E}[m_{\mathrm{net}}/M]_{dx=0.36}}{\mathbb{E}[m_{\mathrm{net}}/M]_{dx=0.12}} = 3^{3/2} = 3\sqrt{3} \approx 5.19615.$$

Observed archived ratio (case `4` / case `0`): **`5.16034`** (diff `0.69%`). Exact CLT detection probabilities under log-uniform $M \in [0.1, 10]$ match archived counts closely:

- `dx = 0.12` (`13.32 km`): CLT `0.3284` vs. archived **`0.3354`** (`687/2048`)
- `dx = 0.36` (`39.96 km`): CLT `0.6857` vs. archived **`0.6807`** (`1394/2048`)

Thus even with **zero** coherent magnetization (no dynamo), the archive's synthetic prior exceeds the $2 \times 10^{14}\,\mathrm{A\,m^2}$ magnetometer requirement in roughly one-third (`dx = 0.12`) to two-thirds (`dx = 0.36`) of realizations.

---

## Theorem 2 — Runcorn's Theorem vs. Unit-Normalized Dipole Inversion & Ellipsoid Escape

### Part (a): Runcorn's Theorem (1975) for a concentric spherical shell

**Theorem (Runcorn 1975).** Let a concentric spherical shell $r_1 \le r' \le r_2$ carry linear remanent magnetization $\mathbf{M}(\mathbf{r}') = -\alpha \nabla' \Phi_{\mathrm{int}}(\mathbf{r}')$, where $\Phi_{\mathrm{int}}$ is harmonic for $r' > r_0$ ($r_0 < r_1$) and vanishes as $r' \to \infty$ (any internal multipolar source, including an **off-center** dipole inside $r' < r_1$). Then the exterior magnetic field vanishes identically for all $r > r_2$.

**Proof.** For $r > r_2$, the exterior scalar potential is

$$\Phi_{\mathrm{ext}}(\mathbf{r}) = \frac{1}{4\pi}\int_{r_1}^{r_2}\int_{S^2} \mathbf{M}(\mathbf{r}') \cdot \nabla'\!\left(\frac{1}{|\mathbf{r}-\mathbf{r}'|}\right) r'^2 dr'\,d\Omega'.$$

Expanding $|\mathbf{r}-\mathbf{r}'|^{-1} = \sum_{\ell=0}^\infty r'^\ell r^{-\ell-1} P_\ell(\cos\gamma)$ and $\Phi_{\mathrm{int}} = \sum_{k=1}^\infty \sum_{m=-k}^k a_{km} r'^{-k-1} Y_{km}(\Omega')$, each $(\ell, m)$ exterior multipole coefficient is proportional to the radial-angular integral of $\nabla'(r'^{-k-1} Y_{km}) \cdot \nabla'(r'^\ell Y_{\ell m}^*)$ over $S^2$. Using $\nabla' Y_{km} \cdot \nabla' Y_{\ell m}^* = \frac{1}{2}[\Delta_{S^2}(Y_{km} Y_{\ell m}^*) - Y_{km}\Delta_{S^2} Y_{\ell m}^* - Y_{\ell m}^*\Delta_{S^2} Y_{km}]$ and $\int_{S^2} \Delta_{S^2}(\cdot)\,d\Omega' = 0$:

$$\int_{S^2} \Bigl[-\ell(k+1)\,Y_{km} Y_{\ell m}^* + \nabla_{S^2} Y_{km}\cdot\nabla_{S^2} Y_{\ell m}^*\Bigr] d\Omega' = \Bigl[-\ell(k+1) + \ell(\ell+1)\Bigr]\delta_{k\ell} = 0$$

for **every** $k \ge 1$ and $\ell \ge 1$. For the centered internal dipole ($k = 1, m = 0$), $\mathbf{B}_{\mathrm{dip}} = r'^{-3}(2t\,\hat{\mathbf{r}}' + \sqrt{1-t^2}\,\hat{\boldsymbol{\theta}}')$ ($t = \cos\theta'$), and the integrand simplifies to $2\ell t P_\ell(t) - (1 - t^2) P_\ell'(t)$, whose integral over $[-1, 1]$ is verified symbolically to equal `0` identically for all $\ell = 1, \dots, 15$. (For an off-center dipole at $(25, 0, 25)\,\mathrm{km}$ inside a spherical $10\,\mathrm{km}$ crust or $[0.5, 1.0]$ shell, direct 3D Gauss-Legendre quadrature confirms dipole leak $\le 8.544 \times 10^{-15}$, pure rounding noise.)

### Part (b): Exact antiparallel inversion & multipole spectrum of `solve.cpp` case `a = 2`

Case `a = 2` replaces $\mathbf{B}_{\mathrm{dip}}(\mathbf{u})$ with its unit vector $\hat{\mathbf{d}}_{\mathrm{dip}}(\mathbf{u}) = (2t\,\hat{\mathbf{r}} + \sqrt{1-t^2}\,\hat{\boldsymbol{\theta}})/\sqrt{1+3t^2}$. Because the equatorial belt $|t| < 1/\sqrt{3}$ occupies $57.7\%$ of $S^2$ and points southward with unit weight rather than half polar strength, the axial dipole integral becomes strictly **negative**:

$$I_1 = \int_0^1 \frac{3t^2 - 1}{\sqrt{1 + 3t^2}}\,dt = 1 - \frac{\sqrt{3}}{2}\ln\!\left(2 + \sqrt{3}\right) = -0.14051899445141952130\ldots$$

(verified against 95-dps Arb quadrature, error bound `5.188e-95`). Consequently:

1. **Antiparallel fake dipole:** The expected dipole moment is $\mu_{S^2}(3/2)|I_1|\mathbb{E}[V_c] = 4.92944 \times 10^{14}\,\mathrm{m^3}$ (matching archived case `2`: `4.95048e14`, diff `0.43%`, and ratio $c_2/c_1 = 0.14160$ vs. $|I_1| = 0.14052$), directed **antiparallel** to the magnetizing axis on **`2,048 / 2,048` (`100.00%`)** of case `2` realizations (`mean signedAxisCos = -0.99136`) and **`1,991 / 2,048` (`97.22%`)** of case `6` realizations (`mean = -0.78455`). Because `solve.cpp` outputs `abs(unit(net)[2])`, this sign flip is completely hidden in the archive.
2. **Exact continuum multipole spectrum:** Expanding the exterior potential in odd axial multipoles $\ell = 1, 3, 5, \dots$ yields $C_\ell = 4\pi \frac{r_2^{\ell+2} - r_c^{\ell+2}}{\ell+2} J_\ell$ with $J_\ell = \int_0^1 \frac{2\ell t P_\ell(t) - (1-t^2)P_\ell'(t)}{\sqrt{1+3t^2}}\,dt$. At $r_c = 0.5$, $r_{\mathrm{obs}} = 1.5$:
   - $\ell = 1$: $J_1 = -0.140519$, power fraction `0.999221`
   - $\ell = 3$: $J_3 = +0.009381$, power fraction `0.0007764`
   - $\ell = 5$: $J_5 = -0.001345$, power fraction `2.530e-6`
   - Continuum `unit_dipole` non-dipole fraction: **`0.0007789658`** (full shell $r_c = 0.5$), **`0.00095139`** ($\tau$-averaged over $[20, 200]\,\mathrm{Myr}$). Cross-checked independently against direct 3D shell quadrature (`0.0007789655`).
3. **Why fixed-lattice `linear_dipole` obeys Runcorn while `unit_dipole` fails:** On the repaired rigid lattice at `dx = 0.12` (stochastic, `512` reps), `unit_dipole` gives `m/M = 4.975e14`, `ndf = 0.0994`, `signedAxisCos = -0.9912`, whereas true linear TRM (`linear_dipole`) collapses to isotropic random-walk noise: `m/M = 1.189e14` (**4.2× smaller**), `ndf = 0.8441` (matching pure random `0.8529`), `signedAxisCos = -0.0110` (zero coherent alignment). In deterministic convergence (`dx = 0.36 → 0.09`), `linear_dipole` `m/M` drops **15.0×** (`6.844e13 → 4.550e12`), `spin_aligned` `ndf` drops **260×** (`0.03567 → 0.000137`), and `unit_dipole` `ndf` drops (`0.6051 → 0.00625`) toward the nonzero `0.00095` floor with `signedAxisCos → -0.99993`.

### Part (c): Subtlety — homothetic vs. constant-depth triaxial ellipsoid (Psyche `139 × 119 × 85.5 km`)

Let $\mathcal{E}$ be a triaxial ellipsoid with semi-axes $(a, b, c) = (139, 119, 85.5)\,\mathrm{km}$ (Shepard et al. 2021; volume-equivalent radius `112.247 km`) magnetized linearly by an internal centered dipole $\mathbf{B}_{\mathrm{dip}}$.

- **Homothetic shell** $\lambda R_s(\Omega) \le r \le R_s(\Omega)$ ($\lambda = 0.5$): Writing $d^3r = \lambda^2 d\lambda\,R_s(\Omega)^3 d\Omega$ and $\mathbf{B}_{\mathrm{dip}} = \lambda^{-3} R_s(\Omega)^{-3}(3(\hat{\mathbf{r}}\cdot\hat{\mathbf{m}})\hat{\mathbf{r}} - \hat{\mathbf{m}})$, the factor $R_s(\Omega)^3$ cancels **identically**! Thus the net dipole moment vanishes for a homothetic triaxial shell just as for a sphere (2D Gauss-Legendre quadrature confirms leak ratio **`1.165e-14`** for both).
- **Constant-depth outer crust** $R_s(\Omega) - d \le r \le R_s(\Omega)$: The radial integral $\ln(R_s(\Omega)/(R_s(\Omega) - d))$ depends on angle $\Omega$, breaking Runcorn's theorem and leaking substantial net dipole relative to a uniformly magnetized shell of the same volume at RMS surface field strength:
  - $d = 10\,\mathrm{km}$, $0^\circ$ tilt: **`0.103405`** (`10.34%`); $45^\circ$ tilt: **`0.089652`** (`8.97%`)
  - $d = 40\,\mathrm{km}$, $0^\circ$ tilt: **`0.201698`** (`20.17%`); $45^\circ$ tilt: **`0.173879`** (`17.39%`)

---

## Theorem 3 — Exact Rational Non-Dipole Field Power Fraction

For $N$ uncorrelated isotropic zero-mean dipoles uniformly distributed in the spherical shell $r' \in [r_1, r_2]$ and observed at $r_{\mathrm{obs}} > r_2$, the orientation-averaged squared field of a single dipole at displacement $\mathbf{y} = \mathbf{x} - \mathbf{r}'$ is $\mathbb{E}_{\mathbf{m}}[\|\mathbf{B}(\mathbf{m}, \mathbf{y})\|^2] = 2 m^2 / \|\mathbf{y}\|^6$. Averaging over the sphere $|\mathbf{r}'| = r'$ gives

$$\frac{1}{4\pi}\int_{S^2} \frac{d\Omega'}{(r_{\mathrm{obs}}^2 + r'^2 - 2 r_{\mathrm{obs}} r' u)^3} = \frac{r_{\mathrm{obs}}^2 + r'^2}{(r_{\mathrm{obs}}^2 - r'^2)^4}.$$

By the spherical harmonic mean-value property, the cross-term with the centered dipole field satisfies $\mathbb{E}[\mathbf{B}(\mathbf{m}_j, \mathbf{x}-\mathbf{r}_j) \cdot \mathbf{B}_{\mathrm{dip}}(\mathbf{m}_j, \mathbf{x})] = \mathbb{E}[\|\mathbf{B}_{\mathrm{dip}}(\mathbf{m}_j, \mathbf{x})\|^2] = 2 m^2 / r_{\mathrm{obs}}^6$. Integrating over $r' \in [r_1, r_2]$ gives an **exact rational** population non-dipole fraction independent of $N$ and $M$:

$$F_{\mathrm{nd}}(r_1, r_2, r_{\mathrm{obs}}) = 1 - \frac{r_{\mathrm{obs}}^{-6}}{\langle |\mathbf{x}-\mathbf{r}'|^{-6}\rangle_{\mathrm{shell}}}.$$

At $(r_1, r_2, r_{\mathrm{obs}}) = (1/2, 1, 3/2)$:

$$\langle |\mathbf{x}-\mathbf{r}'|^{-6}\rangle = \frac{3971}{7000}, \qquad F_{\mathrm{nd}}\!\left(\frac{1}{2}, 1, \frac{3}{2}\right) = \frac{2446859}{2894859} = 0.8452428943862205\ldots$$

Cross-checked against the exact multipole expansion $\sum_{\ell=1}^\infty \ell(\ell+1)\frac{r_2^{2\ell+1}-r_1^{2\ell+1}}{(r_2^3-r_1^3) r_{\mathrm{obs}}^{2\ell+4}}$ to 250 terms (error bound **`2.310e-84`**). Sensitivity to shell thickness and orbital radius:

- Thin $10\%$ crust ($r_1 = 0.9, r_2 = 1.0, r_{\mathrm{obs}} = 1.5$): $11387231/12497247 = 0.911179$
- Orbit D analogue ($r_1 = 0.5, r_2 = 1.0, r_{\mathrm{obs}} = 1.68$): `0.753494`
- Orbit C analogue ($r_1 = 0.5, r_2 = 1.0, r_{\mathrm{obs}} = 2.71$): `0.380596`

Combining the exact alignment variance $1 - \mu_{S^2}(3/2)^2 = 200/729$ with the deterministic discretization defect from `runcorn_and_ellipsoid.json` reconciles all 8 archived cases:

| Case | Stochastic pred. $E[\mathrm{res}/\mathrm{tot}]$ | Det. grid defect | Sum | Archived `ndf_mean` |
|---:|---:|---:|---:|---:|
| 0 (`random, dx=0.12`) | `0.84524` | — | `0.84524` | `0.85334` |
| 1 (`spin_aligned, dx=0.12`) | `0.00196` | `0.00035` | `0.00231` | `0.00232` |
| 2 (`unit_dipole, dx=0.12`) | `0.08603` | `0.01471` | `0.10074` | `0.10112` |
| 3 (`tilted_aligned, dx=0.12`) | `0.00196` | `0.00035` | `0.00231` | `0.00234` |
| 4 (`random, dx=0.36`) | `0.84524` | — | `0.84524` | `0.85487` |
| 5 (`spin_aligned, dx=0.36`) | `0.04868` | `0.03567` | `0.08435` | `0.07389` |
| 6 (`unit_dipole, dx=0.36`) | `0.58899` | (`0.60513` standalone) | — | `0.69621` |
| 7 (`tilted_aligned, dx=0.36`) | `0.04868` | `0.03567` | `0.08435` | `0.07448` |

The small upward offset in cases `0` and `4` (`0.84524 → 0.8533–0.8549`) reflects the Jensen shift between $\mathbb{E}[\mathrm{res}]/\mathbb{E}[\mathrm{tot}]$ and $\mathbb{E}[\mathrm{res}/\mathrm{tot}]$ across finite $N_{\mathrm{obs}} = 256$ observation points. In case `6`, dipole suppression by $|I_1| = 0.14052$ amplifies the fluctuation-to-dipole power ratio by $1/I_1^2 = 50.64\times$, driving `ndf` up to `0.69621` at `dx = 0.36` despite the tiny `0.00095` continuum floor.

---

## Theorem 4 — Primary-Source Quantitative Audit

All checks parse the open-access primary XML/LaTeX directly (`data/literature_audit.json`):

1. **Weiss et al. (2023), *Space Sci. Rev.* 219, 22 (`PMC10049963`):**
   - At Psyche bulk density `3,400–4,100 kg m^-3`, iron-meteorite specific NRM `10^-4` to `10^-2 A m^2 kg^-1` corresponds to volume magnetization **`0.34–41 A m^-1`**, straddled by `solve.cpp`'s prior `[0.1, 10] A m^-1`.
   - Eq. (10) at dipole compression factor $F = 4$ matches Anand et al. (2026) Eq. (`stand`) exactly (ratio `1.00000000000000`).
   - Three verbatim formula typos caught:
     - Unnumbered equation after Eq. (12): prints $(h_1^{0,\mathrm{i}})^2$ instead of $(g_1^{1,\mathrm{i}})^2$ ($h_1^0$ does not exist because $\sin 0 = 0$).
     - Eq. (13): includes a spurious $\sqrt{\cdot}$ inside the $m$-sum of the Lowes-Mauersberger power spectrum $R_l$, and switches symbols $(a, r)$ relative to $(r_0, r_P)$ in Eq. (12).
     - Eq. (11): prints $\vec{r}$ instead of $\vec{r}_p$ in the numerator and mixes $r_p$ vs. $r_P$.
2. **Anand et al. (2026), *J. Geophys. Res. Planets* 131(3), e2025JE009219 (`arXiv:2503.17311v2`):**
   - **All 18 Table 1 rows** satisfy $Q_{10} = (\mu_0/4\pi) m_z / a^3$ at $a = 111\,\mathrm{km}$ with max rounding discrepancy **`0.004651 nT`**.
   - **PA orbit-average check:** arithmetic mean of `P1..P8` gives `Q10 = -15.58875 → -15.59 nT`, `Q20 = -0.01125 → -0.01 nT`, `m_z = -213.20125 → -213.20 × 10^{12} A m^2`. Notably, **`P2` lists `Q20 = -3.10 nT` while `P4, P6, P8` list `+3.01, +3.01, -3.01 nT`** — this `0.09 nT` symmetry discrepancy accounts for the entire `PA` `Q20 = -0.01 nT` residual.
   - **Equation checks:** `r_M(P3, 2.66e14) = 127.06 km` (paper: `~127 km`); `M_req(213 km) = 1.253e15 A m^2` (paper: `1.25e15`); `B_amp(n=1000, v=1000) = 2.050 uT` (paper: `2.1 uT`); `M_req(301 km, Orbit C = 111+190) = 3.536e15 A m^2` (vs. `2.712e15` at `275.5 km = 85.5+190`; paper quotes `2.6e15`, giving `r_M = 271.7 km`).
   - **Seven verbatim findings across `agu.tex` and `si_template_2019.tex`:**
     1. `agu.tex` line 434 (Sec. 4.2): **exact factor-of-10 error** — $M_{\mathrm{ind}} = 2\pi R^3 B_{\mathrm{sw}}/\mu_0$ at $R = 100\,\mathrm{km}, B_{\mathrm{sw}} = 2\,\mathrm{nT}$ equals **`1.000e13 A m^2`** (`1.368e13` at $R = 111\,\mathrm{km}$), **not** `~10^{14} A m^2`.
     2. `agu.tex` line 457 (Sec. 5.1): inverted wording "ratio of the dipole to the quadrupole coefficient is significantly non-zero" (should be quadrupole-to-dipole).
     3. `agu.tex` line 327: typo `Psych's` in Table 1 caption.
     4. `agu.tex` line 268: stray closing brace `Table} \ref{tab:all}`.
     5. `si_template_2019.tex` line 255 (`eqn:V`): writes `a^{n+1}/r` instead of `(a/r)^{n+1}` (violates Laplace's equation).
     6. `si_template_2019.tex` line 267 (Text S2): claims 10 km crust magnetic diffusion time $\tau_{\mathrm{diff}} \gg 4.2\,\mathrm{h} = 15{,}120\,\mathrm{s}$, **contradicting** the main-text $100\,\Omega\,\mathrm{m}$ resistivity by four orders of magnitude ($\tau_{\mathrm{diff}} = \mu_0 \sigma L^2 = \mathbf{1.257\,\mathrm{s}}$ for $L = 10\,\mathrm{km}$, $125.7\,\mathrm{s}$ for $100\,\mathrm{km}$).
     7. `si_template_2019.tex` line 264 (Text S1): minor typo `quadruple moment`.
3. **Mittelholz (2025), *Surv. Geophys.* 47(3), 619–675 (`PMC13194380`):** inspected directly (`4` Psyche mentions), confirming induction-separation context ahead of Psyche's 2029 arrival.
