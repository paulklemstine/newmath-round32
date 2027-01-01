# Round 32 Track 3 — Soft-syndrome E8/A2-GKP + [[7,1,3]] Steane (H3A) and genus-2 Siegel theta of E8⊕E8 vs D16+ (H3B)

**Date:** 2026-12-31 (Round 32, Track 3).
**Script:** `../experiments/pythagorean_zeta_round32_gkp_siegel.py`
**Output:** `../experiments/output_round32_gkp_siegel.txt` (exit 0, 395 lines, 131.96 s script-reported; 132.69 s wall clock).
**Environment:** Python 3.12.3; numpy 2.5.2; numba 0.68.0; fpylll True; sympy 1.13.1; cypari2 True (PARI 2.17.2).
**Scope:** H3A uses exact nearest-lattice decoders and float64 Monte Carlo (`SEED_BASE=20261232`); H3B uses exact integer/Fraction arithmetic, exact modular linear algebra, and exact theta-constant products. `/home/raver1975/lean` is read-only and was never touched; every file written is under `/home/raver1975/newmath`.

## 0. Verdict in one box

1. **H3A — soft-syndrome decoding beats the hard-decision null control in all 28 sampled cells, but `E8 + Steane` does NOT beat `A2 + Steane` in the fixed-LE threshold `gamma_th`.** With 100,000 shots per (Δ,γ,lattice) point (700,000 inner blocks), the soft MAP decoder has lower logical failure than the hard Steane decoder in 14/14 E8 cells and 14/14 A2 cells; the improvement ratio `LE_hard/LE_soft` ranges from 1.33 to 3.61 (E8) and 2.10 to 3.30 (A2).
2. **H3A dB gain is positive only at low loss.** For Δ=0.20, hard ANY-logical dB gain `10 log10(LE_A2/LE_E8)` is `+6.154 [+2.800,+9.508]` at γ=0.02, `+3.865 [+2.374,+5.355]` at γ=0.04, `+0.831 [+0.061,+1.600]` at γ=0.06, then `−0.715` at γ=0.08 and `−3.532` at γ=0.14. For Δ=0.25 it is `+2.478 [+1.158,+3.798]` at γ=0.02, `+0.807 [+0.057,+1.557]` at γ=0.04, then negative from γ=0.06 onward. The E8 and A2 curves cross between γ=0.06 and 0.08 (Δ=0.20) and between γ=0.04 and 0.06 (Δ=0.25), because the 8-dimensional E8 inner block accumulates finite-energy/loss variance faster than the 2-dimensional A2 control (the Round 31 mechanism).
3. **H3A — the fixed-LE threshold ordering is reversed from the low-loss dB ordering.** At `LE_ANY = 0.01`, hard decoding gives γ_th(E8)=0.08629 vs γ_th(A2)=0.09415 (Δ=0.20), shift `−0.00786 [−0.00980,−0.00620]`; at Δ=0.25, `0.06813` vs `0.07651`, shift `−0.00838 [−0.01038,−0.00668]`. Soft decoding gives `0.10267` vs `0.12435` (Δ=0.20), shift `−0.02168 [−0.02386,−0.01910]`; and `0.08403` vs `0.10548` (Δ=0.25), shift `−0.02146 [−0.02376,−0.01887]`. Thus E8 reaches LE=0.01 at a **smaller** γ than A2 in every tested case: the hypothesis that soft E8 beats A2 in γ_th is **falsified** in this model, even though E8 has lower LE at small γ.
4. **H3A model caveat.** The residual-to-likelihood map is a new, explicitly documented model (uniform prior over logical classes `L/2L`; two parity functionals for the two Steane error types; soft decoder receives per-qubit posteriors). It is not a claim of a standard concatenated-code threshold. The hard null control is syndrome-only minimum-weight Hamming decoding; the constant-LLR null control reproduces hard decoding exactly (max `P(L=1|pbar) = 6.33e-2 < 0.5`).
5. **H3B weight 8 — exact vanishing confirmed.** For every half-integral positive semidefinite `T=[[a,b/2],[b/2,c]]` with `0<=a,c<=3` (76 matrices including T=0), `r_{E8⊕E8}^{(2)}(T) = r_{D16+}^{(2)}(T)` with **0 mismatches**. This agrees with the Igusa dimension fact `M_8(Sp4(Z)) = C E_4^{(2)2}` (dim 1) and `S_8(Sp4(Z)) = 0`.
6. **H3B weight 10 — χ10 extracted exactly from a harmonic-weighted E8⊕E8 theta series.** The explicit degree-4 (h=2) harmonic form
   `P(X) = -|x1|²|x2|² + (7/8)(|x1|²|y2|² + |y1|²|x2|²) - |y1|²|y2|² + (x1·x2)² - (7/4)(x1·x2)(y1·y2) + (y1·y2)²`
   satisfies `P(XA)=det(A)²P(X)` and `D11(P)=D22(P)=D12(P)=0` symbolically, and its weighted genus-2 theta series is exactly `Θ_{E8⊕E8,P}^{(2)} = −80640·χ10` for all nonzero T with `a,c<=3` (ratio set `{-3225600}` for `40P`). The invariant harmonic space is 1-dimensional for E8⊕E8 and 0-dimensional for D16+.
7. **H3B weight 12 — χ12 isolated by a cuspidal 24-dimensional Niemeier combination.** A naive two-lattice difference is not cuspidal (its Siegel operator is `−720Δ`), so we use
   `F = 15 Θ_{D24+}^{(2)} − 23 Θ_{E8^3}^{(2)} + 8 Θ_{Leech}^{(2)}`,
   whose genus-1 theta vanishes identically. Then `F = 529920·χ12` exactly for all T with `a,c<=2` (ratio set `{529920}`), where `χ12` is independently computed from Streng's theta-constant formula and normalized to match FLINT's `χ12 = q1 q3 (q2 + 10 + q2^{-1}) + ...`. Both `χ10` and `χ12` pass exact Hecke-eigenform checks at `p=2,3`: eigenvalues `240, 21960` for χ10 and `2784, 107352` for χ12.

## 1. H3A — explicit model

### 1.1 Inner GKP blocks and noise
All variances are per quadrature in `[q,p]=i` units with vacuum variance `1/2`; the reference logical lattice is `sqrt(pi)·L` (Round 30/31 convention G). For `Δ∈{0.20,0.25}` and `γ∈{0.02,0.04,0.06,0.08,0.10,0.12,0.14}`:
\[
\sigma_{\rm tot}^2=\sigma_0^2+\frac{\sinh(2\Delta^2)}{4}+\cosh^2(\Delta^2)\frac{\gamma}{2(1-\gamma)},\qquad \sigma_0=0.25,\qquad \sigma_{\rm eff}=\frac{\sqrt{\sigma_{\rm tot}^2}}{\sqrt{\pi}}.
\]
The envelope and loss terms are the Round 31 Mehler-kernel width and pure-loss width after decoder rescaling. On the grid, `σ_eff` runs from `0.17181565` (Δ=0.20,γ=0.02) to `0.22851210` (Δ=0.20,γ=0.14) and from `0.18201165` (Δ=0.25,γ=0.02) to `0.23638477` (Δ=0.25,γ=0.14). Per block, `x ~ N(0, σ_eff² I_d)` with `d=8` for 4-mode E8 (unit-covolume standard E8) and `d=2` for 1-mode A2 (basis `b1=a(1,0)`, `b2=a(1/2,sqrt(3)/2)`, `a=sqrt(2/sqrt(3))`). Decode to the exact nearest lattice vector `v_hat` and form the Voronoi residual `e = x − v_hat`.

The two hard inner bits per block are:
- **E8:** `φ_X(v) = (v·(e0+e1)) mod 2`, `φ_Z(v) = (v·(e2+e3)) mod 2` (E8 is self-dual, so `v·w ∈ Z`).
- **A2:** if `v_hat = u b1 + v b2`, then `φ_Z = u mod 2`, `φ_X = v mod 2`.

These are two independent linear functionals on the logical Pauli group `L/2L` (`F_2^8` for E8, `F_2²` for A2). Note that the 4-mode E8 GKP block has 8 inner logical bits; the outer Steane code uses only two of them (one X-type and one Z-type per outer qubit), which is part of the ad hoc modelling.

### 1.2 Residual-to-likelihood map (new model)
Under a uniform prior over logical classes `L/2L`, the posterior weight of lattice point `v_hat+u` given residual `e` is proportional to `exp(−|e−u|²/(2σ_eff²))`. Therefore the posterior probability that the bit `φ` differs from the hard decoded bit is
\[
q_\phi(e)=\frac{\sum_{u\in L,\;\phi(u)=1}\exp(-|e-u|^2/(2\sigma_{\rm eff}^2))}{\sum_{u\in L}\exp(-|e-u|^2/(2\sigma_{\rm eff}^2))},
\qquad p_\phi=\begin{cases}q_\phi,&\phi(\hat v)=0\\1-q_\phi,&\phi(\hat v)=1,\end{cases}
\]
where `p_φ` is the posterior probability that the true bit is 1. The E8 sum is evaluated exactly over `u=0` and the 240 E8 roots (112 roots have `φ_X=1`, 112 have `φ_Z=1`); the A2 sum is evaluated exactly over `u,v ∈ [-3,3]²` (origin included).

**Truncation checks (H3A-4).** Comparing the E8 roots-only sum with roots+shell-2 on `N=30,000` blocks gives max `|Δq_X|,|Δq_Z|` of `1.372e-5, 1.380e-5` at σ_eff=0.17182 (mean `1.21e-9`), `5.139e-3, 3.132e-3` at σ_eff=0.22851 (mean `1.00e-5`), and `4.515e-3, 9.224e-3` at σ_eff=0.23638 (mean `2.05e-5`). The A2 7×7 vs 9×9 grid comparison is `0.000e+00` at all three points. Shell-2 is therefore a small correction at the worst noise point and is not included in the full 700k-block production runs; this is an explicit approximation boundary.

**Decoder validation (H3A-3).** At σ_eff=0.170 and 0.230, `N=200,000`: E8 nearest-vector vs exact facet description has `0` mismatches (max `|e| = 0.894104 / 0.929375`); A2 has `0` mismatches (max `|e| = 0.615271 / 0.619959`).

### 1.3 Outer [[7,1,3]] Steane code and decoders
We use CSS with `H_X = H_Z = H`, whose columns are the binary vectors `1..7`:
\[
H=\begin{pmatrix}1&0&1&0&1&0&1\\0&1&1&0&0&1&1\\0&0&0&1&1&1&1\end{pmatrix}.
\]
The rows are weight-4 stabilizers; logical X = logical Z = all-ones (weight 7). For an X-error pattern `b∈F_2^7` with syndrome `s=Hb`, the hard syndrome decoder applies the coset leader `c=0` if `s=0` else the single-qubit `e_k` with column `k` equal to `s`. Since the X-stabilizer group is the even-weight subcode of the `[7,4,3]` Hamming code, the residual `b+c` is a stabilizer iff `wt(b+c)` is even, so hard failure is `L(b) = (wt(b) + 1_{s≠0}) mod 2 = 1`. Z-type errors are treated identically. "ANY" failure means X-type OR Z-type on the same shot.

The **soft Steane decoder** receives the seven bit-1 posterior probabilities `p_i` and computes
\[
P_{\rm soft}=\sum_{e\in F_2^7:\,L(e)=1}\prod_{i=1}^7 p_i^{e_i}(1-p_i)^{1-e_i},
\]
the exact posterior probability that the hard syndrome decoder's logical class is 1. The MAP guess is 1 iff `P_soft>0.5`; the soft-decoder failure event is `guess != L(b_hard)`. The hard-decision null control uses only the syndrome `s=Hb` (minimum-weight correction).

The **constant-LLR null control (H3A-6)** sets all seven `p_i` to one common sample marginal `pbar` (no residual softness). Across all 28 cells, the largest per-bit marginal is `max pbar = 6.464143e-2`, and `max P(L=1|pbar) = 6.332547e-2` at `(Δ=0.25, γ=0.14, E8, bitX)`; both are below 0.5, so the MAP guess is always 0 and the constant-LLR soft failure equals the hard syndrome failure exactly. This confirms that the soft-decoding gain is due to residual-dependent per-qubit likelihoods, not to the use of soft probabilities per se.

## 2. H3A — Monte Carlo results (100,000 shots × 7 outer qubits per point)

### 2.1 Inner block error rate (Round 31 definition `v_hat != 0`, n=700,000 blocks)
| Δ | γ | E8 P_inner [Wilson95%] | A2 P_inner [Wilson95%] |
|---:|---:|---|---|
| 0.20 | 0.02 | 3.5857e-03 [3.45e-03,3.73e-03] | 4.9757e-03 [4.81e-03,5.14e-03] |
| 0.20 | 0.04 | 8.5300e-03 [8.32e-03,8.75e-03] | 8.8357e-03 [8.62e-03,9.06e-03] |
| 0.20 | 0.06 | 1.6860e-02 [1.66e-02,1.72e-02] | 1.3337e-02 [1.31e-02,1.36e-02] |
| 0.20 | 0.08 | 3.0356e-02 [3.00e-02,3.08e-02] | 1.9999e-02 [1.97e-02,2.03e-02] |
| 0.20 | 0.10 | 4.9417e-02 [4.89e-02,4.99e-02] | 2.8174e-02 [2.78e-02,2.86e-02] |
| 0.20 | 0.12 | 7.4956e-02 [7.43e-02,7.56e-02] | 3.7633e-02 [3.72e-02,3.81e-02] |
| 0.20 | 0.14 | 1.0663e-01 [1.06e-01,1.07e-01] | 4.9351e-02 [4.88e-02,4.99e-02] |
| 0.25 | 0.02 | 8.7143e-03 [8.50e-03,8.93e-03] | 8.7800e-03 [8.56e-03,9.00e-03] |
| 0.25 | 0.04 | 1.7567e-02 [1.73e-02,1.79e-02] | 1.3673e-02 [1.34e-02,1.39e-02] |
| 0.25 | 0.06 | 3.0374e-02 [3.00e-02,3.08e-02] | 1.9867e-02 [1.95e-02,2.02e-02] |
| 0.25 | 0.08 | 4.7843e-02 [4.73e-02,4.83e-02] | 2.7437e-02 [2.71e-02,2.78e-02] |
| 0.25 | 0.10 | 7.1850e-02 [7.12e-02,7.25e-02] | 3.6653e-02 [3.62e-02,3.71e-02] |
| 0.25 | 0.12 | 1.0182e-01 [1.01e-01,1.03e-01] | 4.7470e-02 [4.70e-02,4.80e-02] |
| 0.25 | 0.14 | 1.3803e-01 [1.37e-01,1.39e-01] | 5.9301e-02 [5.88e-02,5.99e-02] |

These reproduce the Round 31 grid values within Monte Carlo error (e.g. Δ=0.20,γ=0.10: E8 `4.942e-2` here vs `4.870e-2` in Round 31; A2 `2.817e-2` vs `2.762e-2`). E8 is better only for γ ≤ 0.04–0.06; at higher loss E8's 8D error exceeds A2's.

### 2.2 Logical failure probability, ANY logical error (X or Z), n=100,000
| Δ | γ | hard E8 ANY [Wilson95%] | hard A2 ANY [Wilson95%] | soft E8 ANY [Wilson95%] | soft A2 ANY [Wilson95%] |
|---:|---:|---|---|---|---|
| 0.20 | 0.02 | 8.0e-05 [4.05e-05,1.58e-04] | 3.3e-04 [2.35e-04,4.63e-04] | 6.0e-05 [2.75e-05,1.31e-04] | 1.0e-04 [5.43e-05,1.84e-04] |
| 0.20 | 0.04 | 4.6e-04 [3.45e-04,6.13e-04] | 1.12e-03 [9.31e-04,1.35e-03] | 1.7e-04 [1.06e-04,2.72e-04] | 4.8e-04 [3.62e-04,6.36e-04] |
| 0.20 | 0.06 | 2.23e-03 [1.96e-03,2.54e-03] | 2.70e-03 [2.40e-03,3.04e-03] | 9.3e-04 [7.59e-04,1.14e-03] | 1.03e-03 [8.49e-04,1.25e-03] |
| 0.20 | 0.08 | 7.51e-03 [6.99e-03,8.06e-03] | 6.37e-03 [5.90e-03,6.88e-03] | 3.60e-03 [3.25e-03,3.99e-03] | 2.63e-03 [2.33e-03,2.97e-03] |
| 0.20 | 0.10 | 1.867e-02 [1.78e-02,1.95e-02] | 1.205e-02 [1.14e-02,1.27e-02] | 8.89e-03 [8.33e-03,9.49e-03] | 4.95e-03 [4.53e-03,5.40e-03] |
| 0.20 | 0.12 | 3.948e-02 [3.83e-02,4.07e-02] | 2.038e-02 [1.95e-02,2.13e-02] | 2.144e-02 [2.06e-02,2.24e-02] | 8.92e-03 [8.36e-03,9.52e-03] |
| 0.20 | 0.14 | 7.312e-02 [7.15e-02,7.47e-02] | 3.242e-02 [3.13e-02,3.35e-02] | 4.324e-02 [4.20e-02,4.45e-02] | 1.508e-02 [1.43e-02,1.59e-02] |
| 0.25 | 0.02 | 6.5e-04 [5.10e-04,8.28e-04] | 1.15e-03 [9.58e-04,1.38e-03] | 1.8e-04 [1.14e-04,2.85e-04] | 4.1e-04 [3.02e-04,5.56e-04] |
| 0.25 | 0.04 | 2.35e-03 [2.07e-03,2.67e-03] | 2.83e-03 [2.52e-03,3.18e-03] | 1.02e-03 [8.40e-04,1.24e-03] | 1.07e-03 [8.86e-04,1.29e-03] |
| 0.25 | 0.06 | 6.86e-03 [6.37e-03,7.39e-03] | 5.78e-03 [5.33e-03,6.27e-03] | 3.13e-03 [2.80e-03,3.50e-03] | 2.37e-03 [2.09e-03,2.69e-03] |
| 0.25 | 0.08 | 1.734e-02 [1.65e-02,1.82e-02] | 1.123e-02 [1.06e-02,1.19e-02] | 8.51e-03 [7.96e-03,9.10e-03] | 4.58e-03 [4.18e-03,5.02e-03] |
| 0.25 | 0.10 | 3.607e-02 [3.49e-02,3.72e-02] | 1.973e-02 [1.89e-02,2.06e-02] | 1.897e-02 [1.81e-02,1.98e-02] | 8.67e-03 [8.11e-03,9.26e-03] |
| 0.25 | 0.12 | 6.773e-02 [6.62e-02,6.93e-02] | 3.211e-02 [3.10e-02,3.32e-02] | 3.847e-02 [3.73e-02,3.97e-02] | 1.459e-02 [1.39e-02,1.54e-02] |
| 0.25 | 0.14 | 1.1242e-01 [1.10e-01,1.14e-01] | 4.541e-02 [4.41e-02,4.67e-02] | 6.751e-02 [6.60e-02,6.91e-02] | 2.162e-02 [2.07e-02,2.25e-02] |

The full X-type (|0_L>) and Z-type (|+_L>) tables are in output lines 98–158; X and Z rates agree within their Wilson intervals at every point (e.g. Δ=0.20,γ=0.10,E8 hard: X `1.059e-2 [9.97e-3,1.12e-2]`, Z `1.037e-2 [9.76e-3,1.10e-2]`). The soft MAP error decomposition over all seven γ values is: Δ=0.20 E8 hard X=7994, soft X fp=266/fn=4014 (and Z fp=213/fn=4063); Δ=0.20 A2 hard X=4366, soft X fp=41/fn=1841 (Z fp=48/fn=1779); Δ=0.25 E8 hard X=13844, soft X fp=421/fn=7094 (Z fp=462/fn=7058); Δ=0.25 A2 hard X=6903, soft X fp=83/fn=2888 (Z fp=78/fn=2859). Thus the soft decoder converts many hard logical failures (fn) into successes, while adding few false positives.

### 2.3 E8 vs A2 dB gain `10 log10(LE_A2/LE_E8)` (positive = E8 lower), 95% CI by log-delta
| Δ | γ | hard ANY dB [CI] | soft ANY dB [CI] | hard X dB [CI] | soft X dB [CI] |
|---:|---:|---|---|---|---|
| 0.20 | 0.02 | +6.154 [+2.800,+9.508] | +2.218 [−2.177,+6.614] | +5.798 [+1.520,+10.076] | +1.761 [−3.733,+7.255] |
| 0.20 | 0.04 | +3.865 [+2.374,+5.355] | +4.508 [+2.106,+6.910] | +4.009 [+2.141,+5.877] | +3.680 [+0.743,+6.616] |
| 0.20 | 0.06 | +0.831 [+0.061,+1.600] | +0.444 [−0.773,+1.661] | +1.709 [+0.669,+2.749] | +0.807 [−0.838,+2.451] |
| 0.20 | 0.08 | −0.715 [−1.172,−0.258] | −1.363 [−2.053,−0.674] | −0.381 [−0.991,+0.230] | −0.936 [−1.845,−0.027] |
| 0.20 | 0.10 | −1.902 [−2.214,−1.589] | −2.543 [−3.019,−2.067] | −1.724 [−2.135,−1.313] | −2.034 [−2.656,−1.412] |
| 0.20 | 0.12 | −2.872 [−3.101,−2.643] | −3.809 [−4.146,−3.472] | −2.838 [−3.141,−2.534] | −3.812 [−4.269,−3.356] |
| 0.20 | 0.14 | −3.532 [−3.708,−3.357] | −4.575 [−4.827,−4.323] | −3.485 [−3.720,−3.249] | −4.488 [−4.828,−4.148] |
| 0.25 | 0.02 | +2.478 [+1.158,+3.798] | +3.575 [+1.169,+5.982] | +2.942 [+1.095,+4.789] | +5.351 [+1.695,+9.007] |
| 0.25 | 0.04 | +0.807 [+0.057,+1.557] | +0.208 [−0.969,+1.385] | +1.240 [+0.217,+2.264] | +0.645 [−0.998,+2.287] |
| 0.25 | 0.06 | −0.744 [−1.223,−0.265] | −1.208 [−1.940,−0.476] | −0.509 [−1.152,+0.134] | −0.904 [−1.893,+0.085] |
| 0.25 | 0.08 | −1.887 [−2.211,−1.563] | −2.691 [−3.182,−2.199] | −1.765 [−2.188,−1.342] | −2.903 [−3.569,−2.237] |
| 0.25 | 0.10 | −2.620 [−2.855,−2.385] | −3.400 [−3.747,−3.054] | −2.549 [−2.862,−2.235] | −3.101 [−3.566,−2.637] |
| 0.25 | 0.12 | −3.241 [−3.420,−3.063] | −4.211 [−4.470,−3.952] | −3.047 [−3.284,−2.810] | −4.045 [−4.397,−3.692] |
| 0.25 | 0.14 | −3.937 [−4.082,−3.792] | −4.945 [−5.152,−4.738] | −3.859 [−4.051,−3.667] | −4.928 [−5.206,−4.649] |

### 2.4 Thresholds at fixed LE = 0.01 (log-linear interpolation on the 7-point grid; binomial bootstrap B=2000)
| Decoder | Δ | E8 γ_th [95% CI] | A2 γ_th [95% CI] | Shift E8−A2 [95% CI] |
|---|---:|---|---|---|
| hard ANY | 0.20 | 0.08629 [0.08512,0.08734] | 0.09415 [0.09279,0.09567] | −0.00786 [−0.00980,−0.00620] |
| hard ANY | 0.25 | 0.06813 [0.06705,0.06908] | 0.07651 [0.07506,0.07812] | −0.00838 [−0.01038,−0.00668] |
| hard X | 0.20 | 0.09881 [0.09768,0.10010] | 0.11345 [0.11171,0.11535] | −0.01464 [−0.01685,−0.01240] |
| hard X | 0.25 | 0.07988 [0.07880,0.08155] | 0.09530 [0.09356,0.09721] | −0.01542 [−0.01754,−0.01308] |
| soft ANY | 0.20 | 0.10267 [0.10134,0.10392] | 0.12435 [0.12225,0.12609] | −0.02168 [−0.02386,−0.01910] |
| soft ANY | 0.25 | 0.08403 [0.08270,0.08528] | 0.10548 [0.10331,0.10731] | −0.02146 [−0.02376,−0.01887] |
| soft X | 0.20 | 0.11638 [0.11531,0.11760] | none in [0.02,0.14] | n/a |
| soft X | 0.25 | 0.09960 [0.09819,0.10130] | 0.13072 [0.12835,0.13294] | −0.03112 [−0.03376,−0.02821] |

At target LE = 0.10, the only crossing in the grid is hard ANY at Δ=0.25, E8: `γ_th = 0.13538 [0.13481,0.13596]`; A2 does not reach 0.10 within γ≤0.14. Soft decoding never reaches LE=0.10 within the grid. Thus the fixed-criterion threshold conclusion is consistent across targets: **A2 has the larger γ_th**, and E8's advantage is confined to lower loss.

### 2.5 Soft vs hard null control (ALL 14 (Δ,γ) differences per lattice)
The soft decoder beats the hard null control at every point (point estimate): improvement ratio `LE_hard/LE_soft` is 1.3333–3.6111 for E8 and 2.1004–3.3000 for A2. In 27 of 28 cells the log-delta 95% CI of the ratio excludes 1; the exception is E8 at Δ=0.20,γ=0.02 where the hard/soft counts are 8 vs 6 and the ratio CI is `[0.463,3.843]`. The soft-vs-hard gain grows with γ for both lattices (e.g., at Δ=0.20,γ=0.14: E8 ratio `1.691 [1.630,1.754]`, A2 ratio `2.150 [2.024,2.284]`).

### 2.6 H3A falsification statement
- **Falsified:** "Soft-syndrome E8-GKP+Steane beats A2-GKP+Steane in logical failure threshold γ_th (at LE=0.01 or 0.10)." In every case E8 has the *smaller* γ_th (shifts `−0.008` to `−0.031` with CIs excluding 0 for LE=0.01). The E8 inner block is better only up to γ≈0.06 (Δ=0.20) or γ≈0.04 (Δ=0.25), where dB gains are +0.8 to +6.2 dB (hard); beyond the crossing the 8D overhead reverses the ordering.
- **Confirmed (within the model):** soft MAP decoding reduces logical failure relative to the hard syndrome null control at all 28 cells, by factors 1.3–3.6, with CIs excluding 1 in 27/28 cells.
- **Not claimed:** a standard concatenated-code threshold. The residual mapping, the use of only two of the inner logical bits, and the syndrome-only hard baseline are explicit model choices.

## 3. H3B — definitions and conventions
For an even lattice `L` of rank `m`, define
\[
\Theta_{L,P}^{(2)}(\Omega)=\sum_{(v_1,v_2)\in L^2} P(v_1,v_2)\exp(\pi i\,(v_1^2\Omega_{11}+2v_1\!\cdot\!v_2\,\Omega_{12}+v_2^2\Omega_{22})).
\]
The unweighted Fourier coefficients are `r_L^{(2)}(T) = #{(v1,v2)∈L² : v1²/2=a, v1·v2=b, v2²/2=c}` for `T=[[a,b/2],[b/2,c]]`, the coefficient of `q^a r^b s^c` with `q=e^{2πiΩ11}`, `r=e^{2πiΩ12}`, `s=e^{2πiΩ22}`. Here `E8` is the standard even unimodular rank-8 lattice, `E8⊕E8` and `D16+ = D16 ∪ (D16+(1/2,...,1/2))` are the two even unimodular rank-16 lattices; `E8³`, `D24+` and `Leech` are rank-24 Niemeier lattices. The Igusa ring is `C[E4,E6,χ10,χ12]` of weights 4,6,10,12, so `dim M_8(Sp4(Z))=1`, `S_8=0`, `dim S_10=1` (spanned by `χ10`), `dim S_12=1` (spanned by `χ12`).

Normalizations: `χ10` is normalized with leading coefficient `a(1,1,1)=1` (so `a(1,0,1)=-2`, matching FLINT's `(q2-2+q2^{-1})q1q3+...`; this differs from Bröker–Lauter's `a([[1,0],[0,1]])=1/2` normalization by a scale factor). `χ12` is normalized with `a(1,1,1)=1` (so `a(1,0,1)=10`, matching FLINT's `(q2+10+q2^{-1})q1q3+...`).

## 4. H3B weight 8 — exact vanishing of Θ_{E8⊕E8}^{(2)} − Θ_{D16+}^{(2)}
- E8 shells n=1,2,3 have exactly `240, 2160, 6720 = 240σ3(n)` vectors; W(E8) shell-transitivity check using alternate representatives has **0 mismatches**.
- E8 genus-2 coefficients were computed as pair counts from shell inner-product histograms (transitivity), then `E8⊕E8` by convolution over `T1+T2=T`. `D16+` coefficients were computed by an exact dynamic program over 16 coordinates in `w=2v` (all-even or all-odd `w`, `Σw_i≡0 mod 4`, `w²=8a`, `w1·w2=4b`).
- Genus-1 checks: `E8⊕E8` and `D16+` both give `q^1..q^3 = [480, 61920, 1050240] = E4²`.

| T=(a,b,c) | r_{E8⊕E8}^{(2)} | r_{D16+}^{(2)} | difference |
|---|---:|---:|---:|
| (0,0,0) | 1 | 1 | 0 |
| (1,0,0) | 480 | 480 | 0 |
| (1,0,1) | 175680 | 175680 | 0 |
| (1,1,1) | 26880 | 26880 | 0 |
| (1,2,1) | 480 | 480 | 0 |
| (2,0,2) | 1461833280 | 1461833280 | 0 |
| (2,1,2) | 953948160 | 953948160 | 0 |
| (3,0,3) | 280603123200 | 280603123200 | 0 |

Over the full range `0<=a,c<=3`, `|b|<=floor(2√(ac))` (76 matrices including T=0): **0 mismatches**. This is the exact weight-8 sanity check: both theta series lie in the 1-dimensional space `M_8(Sp4(Z))`, so they coincide identically.

## 5. H3B weight 10 — χ10 and the explicit harmonic E8⊕E8 extraction

### 5.1 χ10 from theta constants and Borcherds product
`χ10` was computed from the product of the squares of the ten even theta constants `θ[ε;δ]` (`ε,δ∈{0,1}²`, `ε·δ≡0 mod 2`), using exact Laurent-polynomial arithmetic in `q^{1/4}, r^{1/2}, s^{1/4}`. The raw product has `h10(1,1,1)=4096=2^{12}`; dividing by this gives the normalization above. Small coefficients:
`(1,1,1):1, (1,0,1):-2, (1,-1,1):1, (1,2,2):-2, (1,1,2):-16, (1,0,2):36, (2,0,1):36, (2,0,2):32, (2,2,2):240`.
Independent check: the Igusa/Borcherds product
`χ10(p,q,q~) = p q q~ ∏ (1 − p^k q^h q~^d)^{c(4hd−k²)}` with `c(q) = (40θ3⁴−8θ4⁴)/(θ3θ2⁴) = 2q^{-1}+20−128q³+216q⁴−1026q⁷+1616q⁸+...` agrees with the theta-constant `χ10` on all `0<=a,c<=4`, `|b|<=8` with **0 mismatches**.
Hecke eigenform check using the level-1 genus-2 operator `T(p)` on Fourier coefficients: the ratios `(T(p)χ10)(T)/χ10(T)` are exactly `240` for p=2 (T = (1,0,1),(1,1,1),(1,-1,1),(1,1,2),(2,0,1),(2,2,2)) and `21960` for p=3 (T = (1,0,1),(1,1,1),(1,-1,1)).

### 5.2 Explicit harmonic form and weighted theta
Definition 2.4 of a harmonic form of degree `h` on an `m×2` matrix `X=(v1,v2)` requires `P(XA)=(det A)^h P(X)` and `ΔP=0`; its theta series has weight `m/2+h`. For `m=16`, weight 10 means `h=2` and a degree-4 polynomial in the two E8⊕E8 blocks `v_i=(x_i,y_i)`. Solving the invariant linear system gave a 1-dimensional space spanned by
\[
P(X)= -|x_1|^2|x_2|^2+\frac78(|x_1|^2|y_2|^2+|y_1|^2|x_2|^2)-|y_1|^2|y_2|^2+(x_1\!\cdot\!x_2)^2-\frac74(x_1\!\cdot\!x_2)(y_1\!\cdot\!y_2)+(y_1\!\cdot\!y_2)^2.
\]
Symbolic certificates in the script: `P(XA)−det(A)²P(X)=0`, `D11(P)=D22(P)=D12(P)=0` (hence `ΔP=0`). The weighted coefficients were computed exactly via shell-moment convolution and agree with direct shell-1 pair enumeration on test coefficients.

| T=(a,b,c) | 40·Θ_{E8⊕E8,P}^{(2)}(T) | χ10(T) | ratio |
|---|---:|---:|---:|
| (1,0,1) | 6451200 | -2 | −3225600 |
| (1,1,1) | −3225600 | 1 | −3225600 |
| (2,0,2) | −103219200 | 32 | −3225600 |
| (2,1,2) | 774144000 | −240 | −3225600 |
| (3,0,3) | 141668352000 | −43920 | −3225600 |

Over all 75 nonzero T with `a,c<=3` (rank-1 T have both coefficients 0), the ratio set is exactly `{-3225600}`, hence **`Θ_{E8⊕E8,P}^{(2)} = −80640·χ10`**. The exact invariant-space dimensions (degree 4, `GL2`-relative `det²`) are `E8⊕E8: 1` and `D16+: 0`; for D16+ the 11-dimensional invariant space `span{A²,AB,AC,BC,B²,C²,H1,H2,G,K31,K13}` has nullity 0, so the Aut(D16+)-average of P is zero and the corresponding D16+ weighted theta vanishes identically.

## 6. H3B weight 12 — χ12 from a cuspidal 24-dimensional Niemeier combination

`χ12` was computed from Streng's formula
`h12 = Σ_{C in 15 syzygetic tetrads} ∏_{m in T\C} θ_m^4`, normalized by `h12(1,1,1)=32768=2^{15}`. This gives `χ12(1,1,1)=1`, `χ12(1,0,1)=10`, `χ12(1,-1,1)=1`, matching the FLINT/literature expansion `(q2+10+q2^{-1})q1q3+...`. Hecke eigenform check: ratios are exactly `2784` for p=2 (T = (1,0,1),(1,1,1),(1,-1,1),(1,1,2),(2,0,1),(2,0,2)) and `107352` for p=3 (T = (1,0,1),(1,1,1),(1,-1,1)).

A naive two-lattice difference `Θ_{Leech}^{(2)}−Θ_{E8³}^{(2)}` is **not** cuspidal: both rank-24 theta series have constant term 1, and their Siegel operator is `−720Δ` (e.g. the difference has coefficients `−720` at `(0,0,1)` and `+17280` at `(0,0,2)`). We therefore cancel the Siegel operator with a three-lattice combination:
\[
F=15\Theta_{D24+}^{(2)}-23\Theta_{E8^3}^{(2)}+8\Theta_{Leech}^{(2)}.
\]
The genus-1 theta series are `E4³+384Δ` (D24+, root number 1104), `E4³` (E8³) and `E4³−720Δ` (Leech); `15·384+8·(−720)=0`, so `Φ(F)=0` and `F∈S_12(Sp4(Z))=Cχ12`. Computed coefficients (D16/D24+ DP, E8³ triple convolution, Leech shell-2 vectors enumerated with count 196560 and inner-product histogram `{-4:1,-2:4600,-1:47104,0:93150,1:47104,2:4600,4:1}`):

| T=(a,b,c) | F(T) | χ12(T) | ratio |
|---|---:|---:|---:|
| (1,±1,1) | 529920 | 1 | 529920 |
| (1,0,1) | 5299200 | 10 | 529920 |
| (1,±1,2) | −46632960 | −88 | 529920 |
| (1,0,2) | −69949440 | −132 | 529920 |
| (2,±1,2) | −4260556800 | −8040 | 529920 |
| (2,0,2) | 9326592000 | 17600 | 529920 |
| (2,±2,2) | 1475297280 | 2784 | 529920 |

Over all T with `a,c<=2`, the ratio set is exactly `{529920}`, hence **`F = 529920·χ12`** exactly on this range. This is the weight-12 extraction: a cuspidal Niemeier lattice combination isolates the unique weight-12 genus-2 cusp form.

## 7. Proved/exact, numerical, falsified

**Exact / symbolic (no floating-point tolerance in the final identities).**
- H3B weight-8 equality: exact integer pair counts and exact D16+ DP, 0 mismatches over 76 T; E8 shell counts and D16+ genus-1 coefficients exact; `E8⊕E8` and `D16+` genus-1 theta = `E4²` coefficientwise to q³.
- H3B weight-10: symbolic certificates `P(XA)−det(A)²P(X)=0` and `D11P=D22P=D12P=0`; exact weighted coefficients `Θ_{E8⊕E8,P}^{(2)}=−80640χ10` for all 75 nonzero T with `a,c<=3`; exact χ10 from theta-constant polynomials, exact equivalence with the Borcherds product on `0<=a,c<=4, |b|<=8`; exact Hecke ratios at p=2,3. Exact invariant-space ranks (mod two primes, giving rational rank lower bounds; P gives the matching upper bound): E8⊕E8 dim 1, D16+ dim 0.
- H3B weight-12: exact χ12 from Streng's theta-constant formula over the 15 syzygetic tetrads; exact Hecke ratios at p=2,3; exact Niemeier coefficient identity `F=529920χ12` for all T with `a,c<=2`; exact Leech shell-2 count 196560.

**Numerical only.**
- H3A nearest-vector decoder validation (facet mismatches 0/200,000 at σ_eff=0.170 and 0.230), soft-likelihood truncation comparisons, 100,000-shot Monte Carlo logical failure rates, Wilson 95% intervals, log-delta dB intervals and the parametric-binomial threshold intervals. Seeds are fixed in the script (`SEED_BASE=20261232`); all rates are empirical event counts out of 100,000 shots (or 700,000 inner blocks).

**Falsified / negative.**
1. **H3A "soft E8 beats A2 in γ_th" is falsified in this model.** Every reported threshold shift `γ_th(E8)−γ_th(A2)` for LE=0.01 is negative and excludes 0 in 95% CI (hard ANY, hard X, soft ANY, soft X at Δ=0.25); at Δ=0.20 soft X A2 has no crossing in [0.02,0.14] while E8 crosses at 0.11638.
2. **H3A E8 dB advantage does not persist under loss.** It is positive only for γ≤0.06 (Δ=0.20) or γ≤0.04 (Δ=0.25) and becomes negative by −0.7 to −4.9 dB at γ=0.08–0.14.
3. **A naive two-lattice 24D Niemeier difference is not a cusp form** (Siegel operator −720Δ; coefficients at `(0,0,1)=−720`, `(0,0,2)=17280`), so it cannot directly be "the χ12 part"; the three-lattice combination is required.
4. **A naive "degree-2 polynomial" harmonic weighting is not enough.** The GL2-relative `det^h` condition plus pluriharmonicity is essential; for E8⊕E8 the unique degree-4 solution is P above (and gives χ10), while for D16+ no invariant solution exists. Unconstrained harmonic invariant polynomials give nonzero weighted coefficients that are not proportional to χ10.

## 8. Caveats, errata, output map and reproduction

- **H3A model conventions.** The base noise is `σ0=0.25` (Round 30 convention G); all absolute probabilities depend on this choice. The envelope and loss formulas are the Round 31 Gaussian-width conventions. The residual-to-likelihood map and the choice of two parity functionals on `L/2L` are new ad-hoc modelling choices; the E8 block has 8 inner logical bits and the outer Steane code uses only two. The soft decoder assumes per-qubit posterior probabilities from the inner blocks are available, while the hard null control uses only the outer syndrome; this makes the soft-vs-hard comparison a comparison of *decoder information*, not a proof of a physical concatenation threshold. The E8 likelihood uses roots only; the exact shell-1 vs shell-1+2 difference was bounded on 30,000 blocks per point (`max |Δq| = 9.224e-3`, mean `2.05e-5` at the worst σ_eff=0.23638) and not rerun in the production 700,000-block runs.
- **H3A statistics.** All 28 production cells have at least 4 events for the reported hard/soft rates; CIs are Wilson 95%. Threshold CIs are parametric binomial bootstraps on the seven-point grid (B=2000), conditional on log-linear interpolation between adjacent grid points; points outside the bracketing interval are not used. The "mean Bayes risk" columns in output (iii) are posterior diagnostics `mean min(P,1−P)` and are distinct from the empirical MAP failure counts.
- **H3B honesty.** The Igusa ring and cusp-form dimensions, the Borcherds product, Streng's theta-constant formula, the Maass/Specht relations and the Hecke operators are classical ingredients. The new packaging here is the exact weight-8 comparison, the explicit harmonic form P with `Θ_P=−80640χ10`, the explicit 24D Niemeier combination `F=529920χ12`, and the exact invariant-space obstructions. No new Siegel modular form, L-function or analytic continuation is claimed.
- **Output map (395 lines).** H3A definitions/parameters lines 10–53; decoder/truncation validation 54–63; inner error table 67–97; hard table 98–128; soft table 129–159; soft error decomposition 160–165; dB table 166–183; soft-vs-hard table 184–215; constant-LLR control 216–222; thresholds and shifts 223–276; H3A verdict 277–286; H3B shells and weight 8 291–316; weight 10 317–342; weight 12 343–382; H3B verdict 383–394.
- **Reproduce:**
  ```bash
  cd ~/newmath
  python3 experiments/pythagorean_zeta_round32_gkp_siegel.py \
    > experiments/output_round32_gkp_siegel.txt
  ```
  Runtime 131.96 s in the recorded run (exit 0, 395 output lines). All files are under `/home/raver1975/newmath`; `/home/raver1975/lean` was never modified.
