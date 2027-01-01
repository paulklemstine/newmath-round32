# Round 32 Track 4 — High-k semiclassical 2D open-cavity S-matrix and resonances (kL in [50,300])

**Date:** 2026-12-31. **Script:** `experiments/round32_semiclassical_scattering.py` (exit 0, 153.1 s).
**Output:** `experiments/output_round32_semiclassical_scattering.txt` (269 lines).
**JSON:** `experiments/round32_semiclassical_poles.json` (262,934 bytes).
**Files read first:** `round32/directive.md` (Track 4, Part I); `round31/track4-3aperture.md`, `experiments/round31_cavity_3aperture_2d.py`, `experiments/output_round31_cavity_3aperture_2d.txt`, `experiments/round31_cavity_3aperture_2d.json`; `round31/weyl-bgs.md`, `experiments/round31_weyl_resonances.json`; `round29/track5-acoustic-2d.md`, `experiments/round29_acoustic_lossy_2d.py`, `experiments/round29_resonance_table.json`.
`/home/raver1975/lean` was never modified (read-only; no writes there).

## 0. Verdict box

1. **H4A — FALSIFIED.** With the dispersion-free spectral boundary-integral / DtN S-matrix solver, the 3-aperture Generation-N=2 geometry `(1/20,1/6,1/15)` and the matched-total-width single control `17/60` were computed up to `kL = 300` (max window edge `300.419`). The semiclassical decay-rate gap `gamma_min(k) = min_m gamma_m = min_m (-2 Im k_m)` does **not** stabilize as `kL` crosses the diffraction threshold `k w_min = 2 pi` at `k = 40 pi = 125.663706`, and does **not** converge to any Pollicott-Ruelle (PR) gap.
2. **Exact mismatch.** Across the 11 bands `k=50,75,...,300`, `gamma_min` is `0.004846..0.048863` (3-aperture) and `0.003659..0.030359` (matched single). Every band has `gamma_min < 0.0489`, at least `4.1x` below the smallest PR gap `Delta_5 = 0.202106887`; nearest-PR relative deviation is `75.82%..98.19%`. Above threshold (`k>=200`) the relative spread of `gamma_min` is `85.7%` (3-aperture) and `118.8%` (single): no stabilization.
3. **S-matrix unitarity: PASS.** Across all 11 `k`, both geometries, production and refined discretizations (44 cases), `max ||S_norm^H S_norm - I|| = 2.396e-14 < 1e-10` (margin factor `4174`); reciprocity `max ||S_norm - S_norm^T|| = 2.308e-14`. This is an exact algebraic property of the Galerkin scheme (proof in Section 2).
4. **Pole stability: NOT 1e-10.** `M -> 1.5M` at fixed `margin=30` gives max relative pole shift `6.487e-5` over 668 production poles; `M -> 1.5M` plus `margin 30 -> 45` gives `7.719e-5`. Worst `|Delta gamma_min|` is `1.49e-3` (single port, `k=275`). Cause: aperture-edge `r^{2/3}` trace / `r^{-1/3}` derivative singularity truncated by global cosine and waveguide-mode bases. Unitarity meets `<1e-10`; pole positions do not.
5. **3-aperture vs matched single `17/60`.** For `k>=126`, mean `gamma` is `0.313` (3-aperture) vs `0.314` (single); medians are `0.173..0.252` vs `0.169..0.224`. Neither shows PR convergence, and splitting the aperture does not improve PR proximity relative to the matched control.
6. **Solver checks pass.** Closed-cavity `tau_p` residual `<= 6.16e-15`; full-port (semi-infinite strip) finds 0 resonances in `[3,4] x [-0.3,-0.001]`; R-form vs K-form S-matrices agree to `1.005e-15`; Round-31 FD-PML cross-check: 19/19 A seeds matched, median `1.805e-3`, max `3.370e-3`.
7. **Units/scaling caveat.** PR gaps are dimensionless `s`-plane differences `Delta = delta_AC - Re sigma_1(p)`; `gamma = -2 Im k` has units `1/L` and rescales as `gamma/a` under cavity dilation `L -> aL`. The `L=1` comparison used in Round 31 and here is scale-dependent, not a theorem. The dimensionally natural classical rate is the billiard flux `w/(pi A) = 17/(60 pi) = 0.090187801`; high-k mean widths (`0.27..0.47`) are ~3x larger (integrable square billiard, no uniform exponential decay).

## 1. Exact geometry and port model

- Cavity `[0,1]^2`, rigid Neumann walls; apertures on `y=1`.
- 3-aperture Generation-N=2 deleted B-gaps (exact `Fraction`): port 1 `(1/5,1/4)`, width `1/20 = 0.05`; port 2 `(1/3,1/2)`, width `1/6 = 0.166666667`; port 3 `(3/5,2/3)`, width `1/15 = 0.066666667`; total `1/20 + 1/6 + 1/15 = 17/60 = 0.283333333333`.
- Matched-width single control: `(11/40,67/120) = (0.275,0.558333333)`, width exactly `17/60` (asserted).
- Each aperture continues upward as a semi-infinite rigid-walled waveguide of the same width (continuum limit of the Rounds 29/31 PML chimneys). Resonances are poles of the S-matrix between incoming and outgoing propagating transverse waveguide modes.
- Diffraction threshold: `w_min = 1/20`, so `k w_min = 2 pi` at `k = 40 pi = 125.663706`; strictly `lambda << w_min` needs `k >> 125.664`. Bands `50,75,100` are below/around it, `125` is at it, `150..300` above.

## 2. Method: dispersion-free spectral boundary-integral / DtN mode matching

Interior: exact Neumann eigenfunctions of the three rigid sides, `cos(m pi x) cos(q_m y)`, `q_m^2 = k^2-(m pi)^2`, `m=0..M-1`. With top trace `u(x,1)=sum_m U_m cos(m pi x)`, the top normal derivative is `g(x)=sum_m tau_m(k) U_m cos(m pi x)`:

```
tau_m(k) = -q_m tan(q_m)          (oscillatory, q_m^2 = k^2 - (m pi)^2)
tau_m(k) = kappa_m tanh(kappa_m)  (evanescent, kappa_m^2 = (m pi)^2 - k^2)
```

This is one meromorphic function of `z=k^2-(m pi)^2`; its poles are only on the real axis at `cos q_m=0`. Cosine norms: `d_0=1`, `d_m=1/2`.

Ports: orthonormal Neumann waveguide modes `phi_{j,0}=sqrt(1/w_j)`, `phi_{j,n}=sqrt(2/w_j) cos(n pi(x-a_j)/w_j)`, axial wavenumbers `beta_{j,n}=sqrt(k^2-(n pi/w_j)^2)` on the resonance sheet:

```
beta = principal sqrt(k^2 - alpha^2)   if Re(k^2 - alpha^2) > 0  (open, Re beta>0)
beta = i sqrt(alpha^2 - k^2)           if Re(k^2 - alpha^2) <= 0 (closed, decaying)
```

All overlaps `c_{j,n,m}=int_{port j} phi_{j,n}(x) cos(m pi x) dx` are analytic (checked against 200-point Gauss-Legendre to `4.3e-15` during development). The matching system and its small determinant-lemma form are

```
K(k) U = 0,   K(k) = D(k) - C^T diag(i beta(k)) C,   D_m = d_m tau_m(k),
R(k) = I - diag(i beta(k)) C D(k)^{-1} C^T,   det K(k) = det D(k) det R(k).
```

Resonances are zeros of `det R(k)` in `Im k<0`; `gamma=-2 Im k`, `Q=Re k/gamma`. Roots are found by block Sakurai-Sugiura contour moments of `R(k)^{-1}` (`L=24`, `nq=48` Gauss-Legendre nodes per side, two random seeds `11,29` per sub-rectangle), then SVD-based nonlinear Newton polishing on the smallest eigenvalue of `R(k)` (final acceptance `smin(R)<1e-8`).

S-matrix at real `k`: with incident propagating amplitudes `a`, outgoing `b`, `u=C U=a+b`, `T=C D^{-1} C^T`,

```
(I - T diag(i beta)) u = -2 T diag(i beta) a,   b = u - a,
S_norm = diag(sqrt(beta)) S diag(1/sqrt(beta)).
```

**Exact discrete flux conservation (real k).** `D=diag(d_m tau_m)` is real diagonal for real `k`. Multiply `K U = -2 C^T diag(i beta) a` by `U^H`:

```
U^H D U = sum_n i beta_n U_n^* (b_n - a_n).
```

The left side is real. For propagating modes (`beta_n` real), the imaginary part of the right side is `beta_n(|b_n|^2-|a_n|^2)` because `U_n=a_n+b_n`. For evanescent modes `a_n=0` and `i beta_n=-kappa_n` is real, contributing zero imaginary part. Hence `sum_prop beta_n(|b_n|^2-|a_n|^2)=0` for every `a`, i.e. `S^H diag(beta) S=diag(beta)` and `S_norm^H S_norm=I` identically for any truncation `M,N_tot`; the residual is LU roundoff only.

## 3. Solver validation (numerical)

- Closed cavity `tau_p(k)=0` at `k=pi sqrt(p^2+q^2)` for `(p,q)=(0,1),(1,0),(1,1),(1,2),(2,3),(3,4)`: max residual `6.156e-15` (`PASS <1e-12`).
- Full-port limit `port=[0,1]` (semi-infinite strip, no resonances): 0 roots in `[3,4] x [-0.3,-0.001]` (`PASS`).
- S-matrix R-form vs K-form at `k=50` (3-aperture): max `|dS| = 1.005e-15`.
- Round-31 FD-PML N=48 cross-check (`round31_cavity_3aperture_2d.json`): A: `19/19` seeds polished within 10%, median `1.805e-3`, max `3.370e-3`; B: `21/23` within 10%, median `1.870e-3`, max `6.710e-2` (2 very broad seeds fail; differences come from Round-31 `h=1/48` FD and grid-rounded chimneys). First A pairs: `3.163984-0.031407i -> 3.163087-0.034249i` (rel `9.42e-4`), `4.479049-0.091339i -> 4.482548-0.096371i` (rel `1.37e-3`).

## 4. S-matrix unitarity audit

All 44 rows (11 `k` x 2 geometries x production/refined) are in the output and JSON; per-`k` maxima over geometry and discretization:

| k | nprop 3ap | nprop 1 | max `||S_norm^H S_norm-I||` | max reciprocity | PASS <1e-10 |
|---:|---:|---:|---:|---:|:---:|
| 50 | 6 | 5 | `1.317e-15` | `1.179e-15` | YES |
| 75 | 8 | 7 | `3.418e-15` | `3.165e-15` | YES |
| 100 | 11 | 10 | `1.787e-14` | `1.926e-14` | YES |
| 125 | 12 | 12 | `4.707e-15` | `4.504e-15` | YES |
| 150 | 15 | 14 | `6.517e-15` | `5.495e-15` | YES |
| 175 | 17 | 16 | `9.893e-15` | `8.286e-15` | YES |
| 200 | 20 | 19 | `1.459e-14` | `1.379e-14` | YES |
| 225 | 21 | 21 | `7.062e-15` | `6.003e-15` | YES |
| 250 | 24 | 23 | `6.693e-15` | `6.189e-15` | YES |
| 275 | 26 | 25 | `6.325e-15` | `4.969e-15` | YES |
| 300 | 28 | 28 | `2.396e-14` | `2.308e-14` | YES |

Overall max unitarity `2.3955e-14`, max reciprocity `2.3083e-14`. The unnormalized flux residual `||S^H B S-B||` is at most `5.739e-12` because `beta` reaches ~300; its relative value is still `~1e-14`.

## 5. Resonance survey and decay-rate statistics

Production: `M=max(200,round(2k))`, `margin=30`, band width `80 pi/k` (~40 Weyl resonances), `Im k in [-1.0,-1e-5]` (`2e-5 <= gamma <= 2`), 2 BS-S seeds per sub-rectangle, SVD-Newton polish. `found/Weyl` ranges `0.550..0.975` (mean `0.759`); total 668 production resonances over 22 bands. `Delta_p5 = 0.202106887` is the nearest PR gap for every `gamma_min` (it is the smallest).

| k | window `[Re k]` | N 3ap | gmin 3ap | gmed 3ap | gmean 3ap | N 1 | gmin 1 | gmed 1 | gmean 1 | Gmax04 3ap | Gmax04 1 | PR dev 3ap | PR dev 1 |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 50 | [47.487,52.513] | 39 | 0.00485 | 0.22955 | 0.36729 | 35 | 0.00554 | 0.15684 | 0.23747 | 0.06302 | 0.04423 | 97.60% | 97.26% |
| 75 | [71.984,75.336] | 34 | 0.00548 | 0.17346 | 0.34752 | 31 | 0.00366 | 0.13073 | 0.26146 | 0.06110 | 0.05565 | 97.29% | 98.19% |
| 100 | [99.853,102.367] | 38 | 0.00617 | 0.15985 | 0.27337 | 36 | 0.01063 | 0.14976 | 0.29079 | 0.04514 | 0.05841 | 96.94% | 94.74% |
| 125 | [123.585,125.595] | 33 | 0.03739 | 0.21137 | 0.31837 | 30 | 0.02860 | 0.21251 | 0.36018 | 0.05212 | 0.05817 | 81.50% | 85.85% |
| 150 | [149.052,150.728] | 30 | 0.04886 | 0.24234 | 0.32349 | 27 | 0.03003 | 0.19987 | 0.28737 | 0.07111 | 0.04237 | 75.82% | 85.14% |
| 175 | [174.282,175.718] | 28 | 0.04441 | 0.17344 | 0.30315 | 27 | 0.02294 | 0.18742 | 0.33213 | 0.05610 | 0.04213 | 78.03% | 88.65% |
| 200 | [199.652,200.908] | 30 | 0.01933 | 0.19007 | 0.29823 | 28 | 0.01007 | 0.18098 | 0.26221 | 0.08766 | 0.05976 | 90.44% | 95.02% |
| 225 | [224.441,225.559] | 33 | 0.02199 | 0.23085 | 0.33440 | 29 | 0.01227 | 0.17887 | 0.28626 | 0.07641 | 0.06227 | 89.12% | 93.93% |
| 250 | [249.497,250.503] | 30 | 0.02395 | 0.24278 | 0.31803 | 27 | 0.03036 | 0.22400 | 0.46831 | 0.05966 | 0.05174 | 88.15% | 84.98% |
| 275 | [274.543,275.457] | 25 | 0.01584 | 0.25170 | 0.34512 | 22 | 0.01431 | 0.21870 | 0.28100 | 0.05695 | 0.06716 | 92.16% | 92.92% |
| 300 | [299.581,300.419] | 29 | 0.03590 | 0.18279 | 0.27198 | 27 | 0.01842 | 0.16918 | 0.28145 | 0.07905 | 0.07638 | 82.24% | 90.89% |

`Gmax04` (max consecutive gap with `gamma<=0.4`) stays `0.045..0.088` (3-aperture) and `0.042..0.076` (single); relative deviation to any PR value is `56.6%..79.2%`. `Gmax` fluctuates strongly (`0.198..0.918`); isolated coincidences with a PR value (e.g., 3-aperture `k=50`: `0.22530` vs `Delta_p13=0.22365`, `0.74%`) do not persist in `k` or between geometries.

### 5.1 Below vs above the diffraction threshold `k = 40 pi = 125.664`

| observable | k=50,75,100 (below) | k=125 (at threshold) | k=150..300 (above) |
|---|---:|---:|---:|
| 3ap mean of band mean `gamma` | `0.3294` | `0.3184` | `0.3135` |
| 3ap `gamma_min` range | `0.00485..0.00617` | `0.03739` | `0.01584..0.04886` |
| single mean of band mean `gamma` | `0.2632` | `0.3602` | `0.3141` |
| single `gamma_min` range | `0.00366..0.01063` | `0.02860` | `0.01007..0.03036` |

Mean widths are already similar across the threshold (consistent with equal total aperture width `17/60`), but `gamma_min` and the gap statistics keep fluctuating strongly; nothing locks onto a PR value after the wavelength becomes smaller than `w_min`.

## 6. Pole stability under discretization refinement

Per-`k` maxima over both geometries (all 22 dual rows are in the output/JSON):

| k | M prod->ref | max rel (M only, margin=30) | max rel (combined + margin 30->45) | worst `|d gamma_min|` (combined) |
|---:|---|---:|---:|---:|
| 50 | 200->300 | `5.657e-5` | `2.842e-5` | `1.39e-5` |
| 75 | 200->300 | `6.487e-5` | `5.240e-5` | `1.78e-5` |
| 100 | 200->300 | `2.585e-5` | `7.719e-5` | `1.19e-5` |
| 125 | 250->375 | `2.771e-5` | `4.339e-5` | `7.48e-5` |
| 150 | 300->450 | `2.359e-5` | `1.722e-5` | `3.41e-5` |
| 175 | 350->525 | `2.455e-5` | `1.364e-5` | `7.34e-5` |
| 200 | 400->600 | `2.522e-5` | `4.580e-5` | `2.18e-5` |
| 225 | 450->675 | `2.794e-5` | `2.665e-5` | `9.44e-5` |
| 250 | 500->750 | `1.101e-5` | `2.704e-5` | `1.16e-5` |
| 275 | 550->825 | `1.776e-5` | `1.634e-5` | `1.49e-3` |
| 300 | 600->900 | `8.846e-6` | `9.094e-6` | `1.53e-4` |

Overall **max relative pole shift `6.487e-5` for `M->1.5M` only** and `7.719e-5` combined. 666/668 (M only) and 667/668 (combined) poles match within `|dk|<0.01`. The one unmatched combined pole is the narrow single-port state near `275.4053-0.007153i` (production), nearest refined `275.4241-0.02073i` (`|dk|=0.0232`, relative `8.4e-5`), causing the `1.49e-3` shift in `gamma_min` at single `k=275`. Pole stability is therefore `~1e-4` relative, **not** `1e-10`.

## 7. Proved / numerical / falsified ledger

**Proved (exact algebra / analytic structure).** Rational geometry `1/20+1/6+1/15=17/60=67/120-11/40`, identical total aperture measure. `tau_m(k)` is meromorphic in `k^2`, poles only on the real axis at `cos q_m=0`; closed-cavity eigenvalues are exactly `k=pi sqrt(p^2+q^2)`. For real `k`, the Galerkin S-matrix obeys exact flux conservation `S^H diag(beta) S=diag(beta)` and `S_norm^H S_norm=I` for any truncation `M,N_tot` (Section 2 proof).

**Numerical (finite M, finite port modes, computer-assisted).** Unitarity max `2.396e-14` over 44 cases; reciprocity max `2.308e-14`. Reach `kL=300` (window up to `300.419`), 11 bands, 668 production poles, 22-39 per band vs Weyl 40 (`found/Weyl = 0.550..0.975`). `gamma_min(k)` never stabilizes; all bands `gamma_min < 0.0489` vs smallest PR `0.202107`, nearest-PR relative deviation `75.82%..98.19%`. Pole stability max `6.487e-5` (M only) / `7.719e-5` (combined), not `1e-10`. Round-31 cross-check: 19/19 A seeds within `3.4e-3` relative; 21/23 B seeds within 10% (median `1.9e-3`, max `6.7e-2`).

**Falsified / not established.**
- **H4A is FALSIFIED**: no stabilization of `gamma_min(k)` across the diffraction threshold `k=40 pi`, and no quantitative convergence to any PR resonance gap.
- The directive's parenthetical "kL in [50,300] where lambda << w_min" holds only above `k~126`; bands `50,75,100` are below/around threshold; no convergence appears even after crossing it.
- **Pole stability to 1e-10 is NOT established** (actual `~1e-4`). Pole-list completeness is not certified below `Im k=-1` (`gamma=2`) or above `Im k=-1e-5` (`gamma=2e-5`); some very broad resonances may lie outside the search strip, but `gamma_min` (smallest `gamma`) is unaffected by omitting broad states.
- Mean decay rates do not equal the ergodic classical flux `0.0901878`: high-k mean `gamma` is `0.27..0.47`, median `0.17..0.25`, consistent with the integrable square billiard's non-uniform escape, not a single exponential.

## 8. Reproduction and artifacts

```bash
cd ~/newmath
python3 experiments/round32_semiclassical_scattering.py \
  > experiments/output_round32_semiclassical_scattering.txt
```

Deterministic (exact rational geometry, fixed BS-S seeds `(11,29)`, fixed polish seed `101`); exit code `0`; reported runtime `153.1 s`. Nothing outside `~/newmath` was written; `/home/raver1975/lean` was not modified.
Artifacts:
- `experiments/round32_semiclassical_scattering.py` — solver, validation, unitarity audit, resonance survey, convergence audit, JSON writer.
- `experiments/output_round32_semiclassical_scattering.txt` — 269 lines: all 44 unitarity rows, 22 band tables (full `gamma` lists), 22 dual pole-stability rows, PR reference list, trend and verdict.
- `experiments/round32_semiclassical_poles.json` — production poles, M-only and combined refined poles per band, statistics, convergence records, PR reference list, unitarity audit, validation, verdict.
- `round32/track4-semiclassical.md` — this report.

Output/JSON map:
- `geometry`, `method`, `settings` — exact rational geometry, algorithm
  description, k centers, `M_prod=max(200,round(2k))`, `M_ref=round(1.5*M_prod)`,
  `margin_prod=30`, `margin_ref=45`, `Im in [-1.0,-1e-5]`, unitarity tolerance.
- `validation` — closed-cavity residual, full-port zero-root check, R-vs-K
  S-matrix difference, Round-31 FD-PML pair table.
- `unitarity_audit` — 44 rows with `k`, geometry, setting, `M`, `margin`,
  `nprop`, `unitarity_norm`, `flux_residual`, `reciprocity_norm`, `pass_1e-10`.
- `pr_reference`, `pr_gaps` — PR gap list with provenance.
- `bands` — 22 production bands with full `poles` and `gammas_sorted`, plus
  `refinement_M_only` and `refinement_combined` pole sets.
- `convergence` — per-band M-only and combined refinement matching statistics.
- `trend`, `verdict` — `gamma_min(k)` trend and final H4A falsification flag.
