# Errata and superseding notes

This file records known corrections that override earlier drafts in this repository.

## 1. PGL/root-system height zeta (Rounds 22–23)

- `paper/pgl-height-zeta-rational-scale.md` and `round23/pgl-final.md` contain **transposed
  non-simply-laced root-system formulas** for `C2,ω1`, `B2,ω2`, `B3,ω3`, `C3,ω1`,
  `G2,ω1`, `G2,ω2` and corresponding wrong `σ`, pole, residue, tail, and non-cancellation
  tables. Round-22/23 also had a normalization factor `(q-1)` error and a factor
  `α=q^{σ/D}` error in the cusp-tail liminf/limsup.
- The authoritative corrections and verified formulas are in
  **`round23/audit-roadmap.md`** and `experiments/output_round23_audit.txt`.
  `A_{d-1}`, `A3,ω2`, `D4`, and the coincidental `C2,ω2/B2,ω1` formulas survive; the
  abstract face-sum framework and rank-2 Catalog bridge in Lean remain useful.
- **Lean warning:** `lean/rational-scale/RationalScale/RootSystemHeightZeta.lean`
  formalizes the pre-audit explicit tables for `C2/G2/B2/B3/C3`; its `C2/G2/B2/B3/C3`
  named closed forms should not be cited as the true root-system formulas until corrected.
  The abstract face-sum definitions and rank-2 `CatalogHeightZeta` identity are unaffected.
- Vertical-pole primitive residue divisor is `ζ(d s_{k,m})` (not `ζ(d²k)` for `m≠0`);
  see `round22/pgl-numeric.md` and `round23/audit-roadmap.md`.

## 2. Submitted Berggren–Riemann paper (`round24/paper-submitted.tex`)

- Not correct as written; pervasive `s` vs `s/2` scaling error. True identities and a
  corrected LaTeX skeleton are in `round24/paper-audit.md` and
  `round24/paper-corrected.tex`; see `round24/SUMMARY.md`.
- The square-root-height tree zeta has poles at `s=ρ` (subject to simple zeros and
  non-cancellation), not an isolation of `ζ(s)`. The original detector `S(t;X)` is invalid;
  a corrected primitive-tree detector works (see `round24/spectral-detector-test.md`).

## 3. Earlier local corrections

- Round-18 mean-square `T^{3/2} log^4 T` → Round-19 `T^{165/119+ε}` → Round-23
  `T^{4/3+ε}` (unconditional; see `round23/odt-clt.md`).
- Round-19 D=6/D=8 MZV relation ranks corrected in `round19/multiple-6.md`; weight-16
  selected rows rank 6/relation dim 9, and new relation formulas `5D-6`, etc.
- Round-16 explicit zero-sum omission of triangular `Z_Δ(0)=-3/8` corrected in
  `round18/explicit-zero-sum.md`; full residue bookkeeping in `round19/zero-sum-2.md`.
- Round-21 vertical residue divisor correction in `round22/pgl-numeric.md`.
- Round-22 odd/even relation setup etc. in `round17/multiple-4.md`/`round18/multiple-5.md`.

## 4. Revised synthesis paper and Round-25 corrections

- `round25/revised-paper.tex` core norm-indexed identities are correct; remaining errors
  corrected in `paper/pythagorean-trees-rational-scaling-audited.tex` and
  `round25/revised-audit.md`:
  Corollary 3.2 missing `ζ(2s)`; spectral zero-resonance argument conceptually wrong
  (zeros are zeros, not poles); area is parity-filtered B2/C2 Witten quotient, not su(3);
  `h(-D)`-forest claim false (correct `G[2]` character formula; D=5 has one connected
  solution graph, class-labelled difference isolates a genus Hecke L-function);
  quadruple θ3^3 is pure Eisenstein (no Shimura cusp/BSD link); A/C pure branches parabolic
  but `<A,C>=Γ_θ` has full-circle limit set; Berggren transfer operator yields no new
  Maass eigenvalues.
- Lean: `BoundaryCorrection.lean` and `PerronKernel.lean` added under
  `~/newmath/lean/berggren-zeta/`; analytic Perron/residue/zero part still unformalized.
  `mzv/ShuffleTwoTwo.lean` and copied `BerggrenPellComplete.lean` use `native_decide`;
  `RootSystemHeightZeta.lean` still contains pre-audit non-simply-laced formulas.

## 5. Latest (Rounds 25–26) synthesis paper and blueprint

- `round26/latest-paper.tex` still contains old errors corrected in
  `paper/pythagorean-trees-rational-scaling-audited-v25.tex` and `paper/round26-addendum.md`:
  Corollary 3.2 missing `ζ(2s)`; spectral zero-resonance argument wrong for full/scaled
  lattice; area not su(3); `D=5` not two forests and class-labelled diff not entire;
  `δ_AC≈0.703` false (exact high-precision `0.8289509287±2e-9`); Shimura/Waldspurger/BSD
  claims for unweighted quadruples false; harmonic `k=4` gives weight 11/2 cusp `12 f_{11/2}`.
- New true results: `D=-23,h=3` exact class-character identity
  `Z_Q1-½(Z_Q2+Z_Q3)=2L(s,η(τ)η(23τ))` (primitive version `/ζ(2s)`), verified to n=1e5;
  Leech primitive difference `Q(s)=-720 L(Δ,s)/ζ(2s)`; Lean `ParabolicSubmonoid.lean`
  proving convergence of `{A,C}*` height zeta at s=49/50 (summable), no sorry.
- Lean scope: `BoundaryCorrection.lean` coefficient-level only; `PerronKernel.lean`
  algebraic bound only; `RootSystemHeightZeta.lean` non-simply-laced errata remain;
  `TwinForestD5.lean` only finite-group Fourier/local identity, not analytic two-forest.

## 6. Round-26 paper / Round-27 plan corrections

- `round27/latest-paper.tex` and `round27/plan.md` contain errors corrected in
  `paper/pythagorean-trees-rational-scaling-audited-v26.tex`, `round27/latest-audit-plan.md`,
  and `paper/round27-addendum.md`: D=23 "forest" wording/raw peak claim; harmonic lower
  weights/BSD link; δ_AC 0.703 vs exact `0.8289509287±2e-9`; BGS misapplication;
  0.68<δ<0.72 bracket false; Tunnell vs quadruple-shell mismatch (counterexamples);
  Maass r2/group/length formula corrections; E8 octonion wording; TwinForestD5 Lean scope.
- True new results: explicit 8D W(E8)-harmonic `P8` with `θ_{E8,P8}=34560 Δ` (exact n≤60);
  D=47 cos-weighted L1,L2 match `47.1.b.a`; D=31 matches `31.1.b.a`; Tunnell verified to
  n≤2000 while quadruple-shell BSD claim falsified; Lean `CubicForestD23.lean`; parabolic
  summability improved to 19/20.

## 7. Round 28 Track 2 Lean audit notes

- **Directive E8 Gegenbauer formula correction.** The Round-28 directive quotes
  `C_8^{(3)}(t) = 1/2(3003 t^8 - 5460 t^6 + 3150 t^4 - 588 t^2 + 21)`. This is
  not the `d = 8` (`λ = (d-2)/2 = 3`) Gegenbauer polynomial: it fails the
  Gegenbauer ODE `(1-t²)y'' - 7t y' + 112y = 0` and the 8D zonal Laplacian PDE.
  The correct polynomial, used in `BerggrenZeta/E8HarmonicDelta.lean`, is
  `11520 t^8 - 16128 t^6 + 6720 t^4 - 840 t^2 + 15` (with `C_8^{(3)}(1)=1287`).
- **E8 root-shell Lean scope.** `E8HarmonicDelta.lean` proves the genuine
  vector Laplacian vanishing for the zonal polynomial and evaluates the
  root-power-sum `P8(v) = sum_r (r·v)^8 - 30(v·v)^4 = 144` and the zonal sum
  `sum_r ‖v‖^8 C_8^{(3)}((r·v)/2) = 103680` **conditionally** on an abstract
  `E8RootShell` carrying the exact multiplicities `(126,56,56,1,1)`. It does
  not construct the explicit 240-root set or prove the distribution, the
  power-sum invariant equivalence, weighted theta modularity, or `34560 Δ`.
- **D = -47 and baseline scope.** `DihedralForestD47.lean` proves only finite
  reflection bijections, coefficient equalities, golden-ratio residue-sum
  algebra and `C_5` character identities; no analytic Epstein convergence,
  residues, newform identification, or pole-free entireness is formalized.
  The Round-27 `ParabolicSubmonoid.lean` bound remains only an upper bound
  `δ ≤ 19/20` (no lower bound, sharp abscissa, continuation or spectral gap),
  and `TwinForestD5.lean` remains a finite `ZMod 2` coefficient/local-factor
  model, not an analytic two-forest identity.

## 8. Round 28 directives, results and falsified claims

- **Baseline corrections:** true `δ_AC=0.8289509287±2e-9`, not 0.703; Lean
  `ParabolicSubmonoid` proves only an upper bound (`19/20`), not a two-sided bracket;
  `TwinForestD5.lean` is finite Z/2 algebra only; no analytic “pole-free twin forest”
  theorem; D=5 class-labelled difference has local/ζ(2s) factors and is not entire.
- **Gegenbauer \(C_8^{(3)}\) directive formula is not the standard polynomial**; correct
  `11520t^8-16128t^6+6720t^4-840t^2+15` (C8(1)=1287), giving `P8_zon=720 P8_Round27`.
- **Turyn formula** literal `{(a+x,b+x,a+b+x)}` with full E8 gives `E8^3` (720 roots), not
  Leech; corrected polarized Lepowsky–Meurman/Turyn construction.
- **Track 1 correction to Round 27:** for p≥7 the reported resonance was a real |λ|=1
  spectral-radius crossing, not a zero of det(I−L_{s,ρ}); corrected gaps larger by
  ~0.015–0.042; Δ_p∈[0.202,0.287] for p=5..31 (corrected leading zeros; no uniform proof).
- **LLM quantization falsifications:** Leech shell-3 1 bpw SQNR gain is +1.082 dB (Track4)
  / +1.089 to +1.273 dB (Application2), below the +1.5 dB threshold; E8 shell6 is a single
  W-orbit so balanced truncation infeasible; P8 bias unchanged. High-rate lattice G gains
  are not fixed-rate SQNR gains. Leech 16.7M LUT hardware decode unverified; exhaustive
  decode ~1.28 ms/block, 402.6 MB int8 codebook.
- **Filter/device falsifications:** Λ_AC shows no consistent stopband/ripple advantage over
  symmetric Cantor/quarter-wave controls; 30cm N=2 acoustic tube does not block low hum
  (60 Hz T=.971, 200 Hz T=.771); high-whine only partial with transparent 3.414 kHz needle.
  Low-hum blocking claim falsified. 2D fractal Weyl exponent would be 1+δ/2 or 1+δ, not δ;
  no rigorous PR-to-cavity correspondence; lasing-gap claim speculative.
- **E8 tower:** shell sums match E4Δ (k12), E6Δ (k14), E4E6Δ (k18), weight24 eigenforms
  a2=540±12√144169 (k20); H20^W dim2 so P20 nonunique.

## 9. Round 29 corrections, falsifications, and Prove2me findings

- **Directive baseline corrections (`round29/baseline-audit.md`, 148/149 checks):**
  - `Z_T(2) = 6G/π² - 1/2 = 0.056840309066...`, not `0.05684015`.
  - `D=5` class-labelled difference is
    `2L(s,χ−4)L(s,χ5)/[(1−2^{−s})(1+5^{−s})ζ(2s)]`, finite at `s=1`
    (`0.6850171051`) but **not entire**; `TwinForestD5.lean` is finite `ZMod 2` algebra only.
  - `δ_AC = 0.8289509287 ± 2e-9`, not `0.703`; `ParabolicSubmonoid.lean` proves only
    `Summable (fun w => height w ^ (-(19/20 : ℝ)))`, an upper bound `δ_AC ≤ 19/20`;
    no lower bound, sharp bracket, or two-sided Lean certificate.
  - Directive Tunnell parity reversed: correct is `2A=B` (odd), `2C=D` (even)
    (counterexamples n=27,34).
  - Directive Gegenbauer `C_8^{(3)}(t)` polynomial is nonstandard/nonharmonic; correct
    `11520t^8-16128t^6+6720t^4-840t^2+15`.
  - `D=31` is newform `31.1.b.a`, not `η(τ)η(31τ)`.
- **Track 1 Lean (`InducedJumpMap.lean`, `E8HarmonicTower.lean`):** proved the
  required matrix-power/periodicity/derivative/hyperbolicity bounds and general-k
  Laplacian vanishing; build 8043 jobs, standard axioms only.
- **Track 2 (`track2-complex-ruelle.md`):** H2A window-limited essential gap
  `Δ_ess=0.355511067` (rightmost nonleading zero `0.473439862+12.138059582i`), 24
  nonleading zeros all with `|s32−s40|≤1.48e-7`, but strict `<1e-8` across N=24,32,40
  only for 10/24; N=24 fails at high Im (up to 2.21e-4). H2B principal series dominates
  with `Δ_p∈[0.202107,0.235747]` for p=5,7,11,13; no uniform proof. BGS is not the right
  citation (Γθ is index-3 non-thin lattice). Round-27/28 p≥7 real |λ|=1 crossing correction
  re-confirmed.
- **Track 3 (`track3-e8-s24-d71.md`):** H3A confirmed with
  `det[[c1(1),c1(2)],[c2(1),c2(2)]] = 18788413914270840913920000`; H3B confirmed:
  `D=-71`, class group `C7`, Hilbert class field Galois `D7`, three forms match `71.1.b.a`
  (dim 3, field 3.3.49.1), zero mismatches n≤2000, Hecke multiplicativity 0 violations.
- **Track 4 (`track4-turyn-hessian.md`):** H4A PASS: 85,900-byte table codec,
  exhaustive all 16,773,120 indices 0 mismatches, 50,000/50,000 random roundtrips,
  encode/decode ~0.08/0.054 µs/vec. H4B **falsified**: hybrid shell2+3 gain +0.0049 dB
  unweighted and +0.0018–0.0047 dB Hessian, below +0.1 dB; radial bit costs 1.041667 vs
  1.000000 bpw; ideal codebook-size gain 0.050598 dB; per-block scale absorbs radial
  variance.
- **Track 5 (`track5-acoustic-2d.md`):** lossless TMM `max|R+T−1|=1.78e-15` (N2),
  `1.51e-14` (N3); lossy passive; ±0.2mm MC 0% >5% shift, 0% >30% depth loss, 100% ≥85%
  depth; minimum FDM generation N=2. H5B open-cavity 19 resonances, max consecutive decay
  gap 0.06847: **no spectral gap** at 0.281/0.457, correlation unsupported. OpenSCAD file
  created; no `openscad` binary to render STL.
- **Prove2me (`round29/prove2me-*.md`):** API instructions in
  `~/prove2me_workspace/SKILL.md`/references; API base `https://prove2.me/api/v1`;
  platform v0.15.0 vs stale SKILL v0.9.8; 20 collections; 199 queries indexed 26,974
  unique theorems; 127 details/96 Lean sources fetched; 6 accepted theorems integrated
  into standalone `~/newmath/lean/prove2me-bridge/` (build 8727 jobs, 13 declarations
  standard axioms, no sorry). No newmath theorem found on platform. RH/ERH marked
  Proved on platform require dependency/axiom audit; some theorem names are trivial or
  vacuous. Strong open target: `LefebvreVariations.gegenbauer_positive_definite`.

## 10. Round 30 Track 1 Lean audit notes

- **`DihedralForestD71.lean` is finite/algebraic only.** It proves the exact
  reflection bijections for `Q2±, Q3±, Q4±`, the representation-count and
  formal coefficient equalities, the exact real heptagonal cosine
  cancellations for `j ∈ {1,2,3}`, and finite `C_7` character algebra. It
  does **not** prove Epstein series convergence, the residue `2π/√71`, the
  transition to `1/ζ(2s)` primitivity, or the newform identification with
  LMFDB orbit `71.1.b.a`; those remain the stated analytic gap.
- **`GenericPoleCancellation.lean` is finite-group algebra.** The general
  theorem proves vanishing of the character sum and hence of
  `(∑ χ(g)) * R` for an arbitrary common residue parameter `R`, and the odd
  cosine identity `1 + 2∑_{r=1}^m cos(2πjr/n) = 0` for `n = 2m+1` and
  `n ∤ j`. It is not an analytic zeta or pole-continuation theorem.
- **`NewmathLinks.lean` E8 scope.** The `E_8` lattice is the explicit
  `ℤ`-span of the eight Bourbaki simple roots. `E8_shortest_vec_dominance`
  proves `0 < shortestNonzeroLength E8Lattice ≤ √2` and the lower-bound
  property for all nonzero vectors; it does **not** prove the exact minimum
  `shortestNonzeroLength = √2` (the global minimum proof is not formalized).
  `normShellCount_eq_zero_of_lt_shortest` is therefore stated for
  `0 < r < shortestNonzeroLength`, not for all `r < √2`. The bridge README
  check count is 40 declarations (13 original + 8 NewmathLinks additions + 19
  GenericPoleCancellation additions), all on standard axioms only.

## 11. Round 30 Part A corrections and falsifications (Tracks 2, 4, 5; baseline)

- **Baseline directive errors:** `Z_T(2)=0.056840309066158...` not `0.05684015`; `D=5`
  class-labelled difference not entire; `δ_AC=0.8289509286538317`, not `0.703`/two-sided
  Lean bracket; `D=71` listed `Q3/Q4` order swapped relative to class-group order
  (ascending weights on listed order match traces but fail Hecke multiplicativity: 9
  violations p≤19); `Gal(H/Q)=D7` ≠ `Cl=C7`.
- **Track 1 Lean:** finite/algebraic only (no analytic Epstein/newform theorem); all
  builds and axiom checks standard (`berggren-zeta` 8044 jobs, 108 decls;
  `prove2me-bridge` 8728 jobs, 40 decls). `E8Lattice` shortest-vector theorem gives
  `0<shortest≤√2`, not exact minimum `√2`.
- **Track 2 falsifications:** uint24 codec parity PASS (85,900 bytes, exhaustive
  16,773,120). H2A global-scale Leech 1.02 bpw gives R@10 0.1040 vs binary sign 0.2358
  (FAILS +15%); per-24D-scale Leech 1.67 bpw gives 0.3638 (+54.28% relative). >3% recall
  loss occurs already at 2 blocks/scale. H2B router only dominates at τ=2 (+0.9601 dB);
  fails at most other thresholds and at Model A α=1.0 (E8 +3.5408 dB over Leech despite
  identical κ_diag=1).
- **Track 4:** H4A/H4B confirmed (S28 det value; quaternion B=(-1,-11) forms with
  θ_Q0−θ_Q1=4η²η11² for n≤200). H4C uniform suppression falsified: under unit-covolume
  normalization at σ=0.25 only A2 improves; under standard GKP lattice √π L_unit at
  σ=0.25 A2/D4/E8/Leech gain +3.04/+4.37/+12.89/+38.51 dB, but at σ=0.35 D4/E8 become
  worse than square (−0.38/−0.56 dB) while A2/Leech stay better.
- **Track 5:** H5A cavity-to-Ruelle gap correlation falsified (max gap 0.06847 vs
  nearest Δ=0.202107; G_max truncation-dependent ×9.73); H5B PASS (<0.21% error vs 1.5%);
  OpenSCAD refined but not rendered (no binary).

## 11b. Round 31 Track 2 Lean audit notes

- **`GenericPoleCancellation.character_sum_zero` was already general.**
  Inspection of `Prove2meBridge/GenericPoleCancellation.lean` confirms that
  `character_sum_zero {G} [Group G] [Fintype G] (χ : G →* ℂˣ)` already
  proves finite-group character orthogonality for arbitrary finite groups, not
  just cyclic `C_n`; what was actually limited to `C_n` was
  `character_orthogonality`.  `FiniteAbelianPoleCancellation.lean` therefore
  adds the general `[CommGroup G]` pole-residue theorems, the geometric-series
  witness over the cyclic subgroup generated by `g0`, explicit `C_2 × C_2`
  characters, and biquadratic BQF models for discriminants `-84` and `-120`
  rather than merely duplicating the cyclic result.
- **`QuaternionX011.lean` is finite/exact only.**  It verifies the forms
  `Q0`, `Q1`, their sum-of-squares positive definiteness, the exact counts
  `r_Q0(1..4) = (4,4,8,20)` and `r_Q1(1..4) = (0,12,12,12)` by finite
  enumeration in `{-2,-1,0,1,2}^4` (with coordinate-bound lemmas proving
  completeness for `n ≤ 4`), the differences `(4,-8,-4,8)` and normalized
  differences `(1,-2,-1,2)`, and purely algebraic common-Eisenstein/`C_2`
  residue cancellation.  It does **not** prove modularity of the theta series,
  the all-`n` identity `Θ_Q0 - Θ_Q1 = 4 f11`, or the analytic Eisenstein
  decomposition; those remain stated as a gap.
- **Representation counts are boxed finite computations.**  `repCount` counts
  solutions in `{-2,-1,0,1,2}^4`; `Q0_coord_bounds_of_le_four` and
  `Q1_coord_bounds_of_le_four` prove all integer solutions for `n ≤ 4` lie in
  that box.  No analytic or limit argument is involved.

## 12. Round 30 Track 3 completion and Round 31 results

- **Round 30 Track 3 (also Round 31 Track 1):** Weyl law is **not established** at N≤64.
  Of 149 inside-strip candidates, 51 accepted, 90 fail `|s48−s64|<1e-6` (all `Im>50`),
  8 fail residual; accepted max `|s48−s64|=7.094e-7`. Fits depend on range:
  `[10,100]` β=0.996028±0.039009 (R²=0.87988), `[10,49]` β=1.502629±0.021650
  (R²=0.99217); the first is contaminated by the post-T≈50 rejection plateau.
  `K_EM=8` is numerically unstable for p≥17; with `K_EM=4`, Δ17=0.236423899,
  Δ19=0.232305172, Δ23=0.240242683; floor p≤23 is 0.202106887 at p=5. Finite-p only.
- **Round 31 baseline audit:** Z_T(2)=0.056840309066158..., D=5 not entire, δ_AC=0.8289509286538317
  (not 0.703; Lean only upper bound 19/20), D=71 listed Q3/Q4 swapped vs class-group powers
  (ascending listed weights give 9 Hecke violations p≤19), `GenericPoleCancellation`
  already arbitrary finite group.
- **Track 2 Lean:** `FiniteAbelianPoleCancellation.lean` + `QuaternionX011.lean` added;
  builds `berggren-zeta` 8045 and `prove2me-bridge` 8729 jobs; check_axioms 134/72
  declarations, only standard axioms; no forbidden tokens.
- **Track 3 GKP:** finite-energy envelope `exp(-Δ² n)` has effective variance
  `sinh(2Δ²)/4`; pure loss adds `cosh²(Δ²)γ/(2(1−γ))`. H3A **falsified for E8**
  (max E8/A2 ratio 1.6421; ideal 6.5104). Leech >10× only at ideal (`3055×`) and
  Δ=0.20 with γ≤~0.025; threshold γ10=0.025019 (CI [0.024506,0.025553]); no γ≥0 gives
  10× at Δ=0.30. H3B confirmed: `Θ(Q14_0)−Θ(Q14_1)=6 f14`,
  `Θ(Q15_0)−Θ(Q15_1)=4 f15` through n≤30, Hecke 0 violations.
- **Track 4 3-aperture cavity:** H4A **falsified**; 3-aperture total width 17/60 gives
  G_max=0.07901 vs matched single control 0.09685; PR deviations 60.91% vs 52.08%;
  k_max drift ×8.46. Passivity and matched-width parity checked.
- **Mandatory audits:** `round30_audit.py` 36/36 PASS; `round31_audit.py` 58/58 PASS.

## 13. Round 32 Track 2 Lean notes

- **`QuaternionX014` normalization.** The Round-31 exact identity for the
  level-14 Eichler-order norm forms `Q14_0, Q14_1` is
  `Θ(Q14_0) − Θ(Q14_1) = 6 f14`, i.e. the theta difference starts
  `(6,-6,-12,6)` at `q¹..q⁴`.  The tuple `(1,-1,-2,1)` quoted in the Round-32
  directive is the **normalized** difference `(Θ(Q14_0) − Θ(Q14_1))/6`, not the
  raw difference; the Lean module proves both forms explicitly
  (`thetaDiff_values`, `normalizedDiff_values`).  `Q14_0` is the principal
  class and `Q14_1` the nonprincipal class; the two forms are LLL-reduced
  integral representatives from `experiments/output_round31_gkp_lossy.txt`.
- **`QuaternionX014` is finite/exact only.**  It proves positive definiteness
  by sum-of-squares, the coordinate-bound completeness of `{-2,-1,0,1,2}^4`
  for `n ≤ 4`, the exact counts `(6,0,6,6)` and `(0,6,18,0)`, the finite
  difference table, and purely algebraic common-Eisenstein / `C_2` residue
  cancellation.  It does **not** prove modularity of the theta series, the
  all-`n` identity `Θ(Q14_0)−Θ(Q14_1)=6 f14`, the analytic Eisenstein
  decomposition, or the pole residue at `s = 1`.
- **`NonAbelianTraceCancellation` is finite-dimensional linear algebra.**
  It proves `∑ g, ρ g = 0` and `(∑ g, tr(ρ g)) * R = 0` for arbitrary finite
  groups `G` (no commutativity) and invariant-vector-free representations, and
  instantiates the standard 2D irreducible representation of `S₃`; it does not
  attach any analytic meaning to the abstract residue parameter `R`.
- **`SymplecticHermiteLadder` conventions.**  `LatticeData.detGram` is the
  Gram determinant `det(Gram) = covolume²`, so
  `γ(L) = minNormSq / detGram^(1/rank) = minNormSq / covolume^(2/rank)`.
  With `gramD4` (D₄ Cartan, `det = 4`, `minNormSq = 2`) this gives
  `γ(D₄) = 2 / 4^(1/4) = √2` (not `2 / 2^(1/4)`).
- **`SymplecticHermiteLadder` scope.**  The strict real inequality chain
  `1 < 2/√3 < √2 < 2 < 4`, the Gram determinants for `Z², A₂, D₄`, and the
  minimal norm-squared certificates for `Z², A₂, D₄, E₈` are proved.  The E₈
  determinant and all Leech-lattice invariants are encoded as cited data (the
  24-dimensional Leech lattice is not constructed); the E₈ convex/minimal-norm
  proof uses the explicit Bourbaki-root sum-of-squares identity.  The links to
  `BerggrenZeta/E8HarmonicDelta.lean` and the other project's
  `FractionalTorusHeatTraceShortest.lean` / `NewmathLinks.E8Lattice` are
  documented in the module docstring; the two Lean projects have separate
  lakefiles and are not cross-imported.

## 14. Round 32 Track 4 semiclassical scattering (H4A)

- **H4A falsified; no stabilization or PR-gap convergence.** Deliverables:
  `experiments/round32_semiclassical_scattering.py`,
  `experiments/output_round32_semiclassical_scattering.txt` (269 lines, exit 0,
  153.1 s), `experiments/round32_semiclassical_poles.json`, and
  `round32/track4-semiclassical.md`.  Across `k=50..300` the decay-rate gap
  `gamma_min(k)=min(-2 Im k)` is `0.004846..0.048863` (3-aperture) and
  `0.003659..0.030359` (matched single `17/60`).  Every band is at least 4.1x
  below the smallest PR gap `Delta_5=0.202106887` (nearest-PR relative
  deviation `75.82%..98.19%`); above threshold (`k>=200`) the relative spread
  is `85.7%` (3-aperture) / `118.8%` (single).  No convergence to
  `round31_weyl_resonances.json` gaps occurs.
- **Unitarity PASS, pole accuracy NOT 1e-10.** `max ||S_norm^H S_norm - I|| =
  2.396e-14` over 44 cases (11 k x 2 geometries x 2 discretizations), and
  reciprocity `2.308e-14`.  Pole stability under `M -> 1.5 M` at fixed
  `margin=30` is `6.487e-5` max relative shift (over 668 production poles);
  under `M -> 1.5 M` and `margin 30 -> 45` it is `7.719e-5`.  This does not meet
  a `1e-10` pole-stability standard: the sharp aperture edges have `r^{2/3}`
  trace / `r^{-1/3}` normal-derivative singularities, and the global cosine
  and waveguide-mode bases converge slowly there.  Worst `|Delta gamma_min|`
  is `1.49e-3` (single port, `k=275`; one narrow pole unmatched within
  `|dk|<0.01`).
- **Diffraction-threshold wording correction.** `k w_min = 2 pi` with
  `w_min=1/20` is `k=40 pi=125.663706`, not the low-k edge; the directive's
  `kL in [50,300]` is not all in the `lambda << w_min` regime.  Bands
  `50,75,100` are below/around threshold; no convergence appears after crossing
  it at `125.664`.
- **Units/scaling caveat.** PR gaps are dimensionless `s`-plane gaps
  (`Delta_p = delta_AC - Re sigma_1(p)`), while `gamma = -2 Im k` has units
  `1/L` and rescales under cavity dilation; the `L=1` comparison is
  conventional, not a proved correspondence.  Mean high-k widths
  (`0.27..0.47`) are ~3x the ergodic billiard flux `17/(60 pi)=0.0901878`,
  consistent with the integrable square cavity's non-uniform escape.
- **Completeness caveat.** Searches cover `Im k in [-1.0,-1e-5]`
  (`2e-5 <= gamma <= 2`); 22-39 resonances per ~40 Weyl-expected band were
  found (`found/Weyl=0.550..0.975`).  Very broad resonances outside this strip
  or missed by finite contour order are not certified, but this does not affect
  the smallest-`gamma` gap `gamma_min`.
- **Independent cross-check.** Against Round-31 FD-PML N=48
  (`round31_cavity_3aperture_2d.json`), 19/19 A seeds (3-aperture) match with
  median relative difference `1.805e-3` (max `3.370e-3`); 21/23 B seeds match
  within 10% (median `1.870e-3`, max `6.710e-2`).  Residual differences are
  attributable to the Round-31 `h=1/48` finite-difference discretization and
  grid-rounded chimney widths.


## 15. Round 32 corrections, falsifications and new results

- **Baseline corrections (round32/baseline-audit.md, 163/163 checks):** Z_T(2)=0.056840309066158...;
  D=5 not entire; δ_AC=0.8289509286538317 (not 0.703; Lean only upper bound 19/20);
  D=71 Q3/Q4 listing order vs class-group powers (9 Hecke violations if ascending listed
  order); P8 zonal root value 103680 vs theta shell coefficient 24,883,200; GKP Round31
  ratio label error (printed P_L(A2)/P_L(E8) as E8/A2; true E8/A2 = 0.6088 and 0.1536,
  not 1.6421/6.5104); "symplectic" Hermite invariants are ordinary Hermite invariants;
  W_no-run is a subshift with SFT attractor δ≈0.3980730, not a monoid; at kL=300,
  kw_min/(2π)≈2.39, not >>1.
- **Track 1 (H1A/H1B falsified):** δ_AC=0.828950928653832, δ_AB=0.719498024836644,
  δ_no_run=0.398073004662983. Weyl fits after stability filter: W_AC 50 unique accepted
  (90 stability+8 residual failures), [10,100] β=0.982613±0.038893, [10,49]
  β=1.490546±0.022501; W_AB 94 accepted (15 failures), [10,100] β=1.742969±0.019405;
  W_no_run 17 accepted (2 failures), [10,100] β=0.825752±0.019040, [10,64]
  β=0.874176±0.028754. Removing cusps does not shift β to δ. W_no_run BGS gaps p=5..17:
  0.126680966, 0.099447425, 0.073074301, 0.082270579, 0.113342675, all < W_AC
  (0.202106887,0.234314870,0.235746694,0.223647665,0.236423899); gaps shrink, not widen.
- **Track 2 Lean:** NonAbelianTraceCancellation, QuaternionX014 (counts Q0=(6,0,6,6),
  Q1=(0,6,18,0), thetaDiff=(6,-6,-12,6)=6f14, normalized=(1,-1,-2,1)), and
  SymplecticHermiteLadder (real chain + Gram/min-norm certificates; Leech data cited) all
  build; 8047/8730 jobs; 195/93 axiom-checks standard axioms only; no forbidden tokens.
- **Track 3 (H3A threshold falsified, H3B confirmed):** soft MAP beats hard null control in
  all 28 cells, but E8 fixed-LE γ_th shifts vs A2 are all negative (Δ=.20 LE=.01 hard
  .08629 vs .09415 shift −.00786; soft .10267 vs .12435 shift −.02168). E8 dB gain only
  at low loss (+6.154 at Δ=.20,γ=.02 hard; −0.715 at .08). H3B: weight8 vanishing 0
  mismatches (76 T); weight10 Θ_{E8²,P}=-80640χ10; weight12
  15Θ_D24+−23Θ_E8³+8Θ_Λ24=529920χ12; χ10/χ12 Hecke values verified.
- **Track 4 (H4A falsified):** unitarity max 2.396e-14 (<1e-10) over 44 cases; pole
  stability only 6.487e-5/7.719e-5 (not 1e-10); γ_min(k) 0.00485–0.04886 (3-ap),
  0.00366–0.03036 (single), ≥4.1× below Δ5=.202107; nearest-PR relative deviations
  75.82–98.19%; no stabilization/convergence. Closed-cavity residual 6.16e-15; Round31
  FD-PML 19/19 seeds (median rel diff 1.805e-3).
- **Mandatory audit round32_audit.py:** 71/71 PASS (output_round32_audit.txt).
