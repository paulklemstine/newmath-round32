# Round 32 — summary: cusp-free vs parabolic Weyl/BGS, Lean non-abelian/X0(14)/Hermite, soft-syndrome GKP/Siegel, high-k scattering

**Date:** 2026-12-31. **Scope:** pure math, Lean 4, bosonic QEC, 2D wave/cavity physics only.
All files under `~/newmath/`; `~/lean` untouched (clean `git status`). Directive:
`round32/directive.md`. Mandatory audit: `experiments/round32_audit.py` →
`output_round32_audit.txt`: **71/71 checks pass**.

## 0. Headline box

1. **Baseline audit (`baseline-audit.md`): 163 passed, 0 failed.**
   - Confirmed directive baseline errors: \(Z_{\mathcal T}(2)=0.056840309066158\ldots\);
     \(D=5\) difference not entire; \(\delta_{AC}=0.8289509286538317\), not `0.703`, and
     Lean gives only upper bound `≤19/20`, no two-sided bracket; \(D=71\) Q3/Q4 listing
     order vs class-group powers; 28-module Lean inventory exact.
   - **New erratum:** Round-31 GKP code computes \(P_L(A_2)/P_L(E_8)\) but prints it as
     “E8/A2 ratio”. Thus the directive’s “max E8/A2=1.6421, ideal 6.5104” is inverted;
     true E8/A2 error ratios are `0.6088` and `0.1536`.
   - `P8=103680` is the zonal root value; the theta shell coefficient is
     `240·103680=24,883,200`.
   - **Track 1 caution:** forbidding runs \(A^3,C^3\) is a subshift, not a monoid; its
     SFT attractor is uniformly contracting with \(\delta\approx0.3980730\), but the
     ambient group remains \(\Gamma_\theta\).
   - **Track 2 caution:** level-14 counts are `(6,0,6,6)` and `(0,6,18,0)`, difference
     \(6\cdot(1,-1,-2,1)\); divisor is 6, not 4. “Symplectic Hermite” uses ordinary
     Hermite invariants \(\gamma=\min\|v\|^2/\mathrm{covol}^{2/d}\).
   - **Track 3 caution:** Steane code verified; explicit mapping from 4-mode E8 / 1-mode A2
     inner GKP to 7 outer qubits needed. \(S_8=0\), \(S_{10}=\mathbb C\chi_{10}\),
     \(S_{12}=\mathbb C\chi_{12}\). Unweighted genus-2 theta of \(E_8^{\oplus2}\) and
     \(D_{16}^+\) both equal the unique weight-8 Eisenstein \(E_8^{(2)}\).
   - **Track 4 caution:** at \(kL=300\), \(kw_{\min}/(2\pi)=kL/(40\pi)\approx2.39\), so
     \(kw_{\min}\gg2\pi\) is not reached; 10 cells/\(\lambda\) needs about 477 panels.
     The Ruelle gap set has multiple values (\(\Delta_p=0.2021\ldots0.2402\),
     \(\Delta_{\rm ess}\approx0.3446\)).
2. **Track 1 — phase Weyl / cusp-free BGS (`track1-phase-weyl.md`,
   `round32_phase_weyl.json`): H1A and H1B falsified as stated.**
   - Definitions: \(\mathcal W_{\text{no-run}}\) is the 4-state SFT over \(\{A,C\}\)
     forbidding \(A^3,C^3\), induced on blocks \(C^m A^n\), \(m,n\in\{1,2\}\); its limit
     set is contained in \([6/11,5/7]\), avoiding the parabolic fixed points 0 and 1;
     max block derivative on \([1/2,1]\) is \(4/49\).
   - Hausdorff dimensions agree across \(N=32,48,64\) to \(\le3.3\times10^{-16}\):
     \[
     \delta_{AC}=0.828950928653832,\quad
     \delta_{AB}=0.719498024836644,\quad
     \delta_{\text{no-run}}=0.398073004662983.
     \]
   - All \(\delta<1\); transfer values at \(s=1\) are `0.352652`, `0.337323`, `0.139847`
     — no \(s=1\) pole. \(\mathcal W_{\text{no-run}}\) operator is entire in \(s\)
     (no \(s=1/2\) pole; \(\rho_L(1/2)=0.709283\)).
   - **H1A (after \(|s_{48}-s_{64}|<10^{-6}\)):**
     - \(\mathcal W_{AC}\): 50 unique accepted from 51 raw, 90 stability + 8 residual
       failures; \([10,100]\) \(\beta=0.982613\pm0.038893\); complete stabilized
       \([10,49]\) \(\beta=1.490546\pm0.022501\).
     - \(\mathcal W_{AB}\): 94 unique accepted, 15 stability failures; \([10,100]\)
       \(\beta=1.742969\pm0.019405\), \(R^2=0.98909\).
     - \(\mathcal W_{\text{no-run}}\): 17 unique accepted, 2 stability failures;
       \([10,100]\) \(\beta=0.825752\pm0.019040\), \(R^2=0.95482\); stabilized
       \([10,64]\) \(\beta=0.874176\pm0.028754\).
     - Verdict: removing parabolic cusps does **not** shift \(\beta\) onto
       \(\delta(\mathcal W_{\text{no-run}})\). All three reject \(\beta=\delta(\mathcal W)\).
   - **H1B** (all winners accepted with \(|s_{48}-s_{64}|\le1.25\times10^{-16}\)):
     - \(p=5\): \(\Delta=0.126680966\) vs \(0.202106887\) (AC)
     - \(p=7\): \(0.099447425\) vs \(0.234314870\)
     - \(p=11\): \(0.073074301\) vs \(0.235746694\)
     - \(p=13\): \(0.082270579\) vs \(0.223647665\)
     - \(p=17\): \(0.113342675\) vs \(0.236423899\)
     - Removing cusps does not widen absolute BGS gaps; gaps shrink roughly with
       \(\delta\) (\(\delta_{\text{no-run}}/\delta_{AC}=0.4802\)). Non-principal irreps
       dominate for \(p=7,11,13,17\).
3. **Track 2 Lean (`lean-track2.md`): all three modules built, standard axioms only.**
   - `Prove2meBridge/NonAbelianTraceCancellation.lean`: arbitrary finite group
     `[Group G] [Fintype G]` and representation `ρ : G →* Matrix (Fin n) (Fin n) ℂ`;
     `HasNoInvariantVector`, `group_average_mulVec_eq_zero`,
     `group_average_eq_zero : (∑ g, ρ g) = 0`, `trace_sum_eq_zero`,
     `trace_mul_residue_zero`; explicit 2D irreducible `S_3` rep with
     `rhoS3_invariant_free`, `s3_group_average_eq_zero`, `s3_trace_sum_zero`,
     `s3_trace_mul_residue_zero`, `s3_noncommutative`.
   - `BerggrenZeta/QuaternionX014.lean`: forms `Q0,Q1`; SOS completions
     `twelve_mul_Q0/Q1`; positivity; Schur/box completeness; counts
     `Q0=(6,0,6,6)`, `Q1=(0,6,18,0)`; `thetaDiff=(6,-6,-12,6)=6f14`;
     `normalizedDiff=(1,-1,-2,1)`; algebraic common-Eisenstein/`C2` residue
     cancellation.
   - `BerggrenZeta/SymplecticHermiteLadder.lean`: exact chain
     \(1<2/\sqrt3<\sqrt2<2<4\); Gram determinants for \(\mathbb Z^2,A_2,D_4\), E8 Cartan,
     positivity/minimal norms for \(\mathbb Z^2,A_2,D_4,E_8\); Hermite invariants
     `1,2/√3,√2,2,4`; covolume/certification bundles; Leech invariants as cited data.
   - Builds: `berggren-zeta` 8047 jobs, `prove2me-bridge` 8730 jobs; both axiom checks
     exit 0 (195 and 93 declarations), standard axioms only; no forbidden tokens.
4. **Track 3 GKP+Steane / genus-2 Siegel (`track3-gkp-siegel.md`):**
   - H3A: soft MAP beats hard syndrome-only null control in all 28 cells (ratios
     1.33–3.61 for E8, 2.10–3.30 for A2); constant-LLR control reproduces hard decoding
     exactly. E8 has positive dB gain only at low loss: \(\Delta=0.20\) hard ANY dB
     `+6.154 [+2.800,+9.508]` at \(\gamma=0.02\), falling to `-0.715` at \(\gamma=0.08\);
     curves cross between \(\gamma=0.06,0.08\) (\(\Delta=.20\)) and \(0.04,0.06\)
     (\(\Delta=.25\)). **H3A threshold hypothesis falsified:** all fixed-LE threshold
     shifts are negative, e.g. `LE_ANY=0.01`, \(\Delta=.20\), hard
     \(\gamma_{\rm th}(E8)=0.08629\) vs \(A_2=0.09415\)
     (shift `-0.00786 [-0.00980,-0.00620]`); soft `0.10267` vs `0.12435`
     (shift `-0.02168 [-0.02386,-0.01910]`).
   - H3B: weight-8 exact vanishing for all 76 half-integral \(T\) with
     \(0\le a,c\le3\) (0 mismatches). Weight 10: explicit harmonic \(P\) gives
     \(\Theta_{E_8^{\oplus2},P}^{(2)}=-80640\,\chi_{10}\) over all 75 nonzero \(T\)
     with \(a,c\le3\); invariant harmonic dims E8⊕E8 =1, D16+ =0; \(\chi_{10}\)
     cross-checked against Borcherds product (0 mismatches), Hecke eigenvalues
     \(T(2)=240,T(3)=21960\). Weight 12:
     \[
     15\Theta_{D_{24}^+}-23\Theta_{E_8^3}+8\Theta_{\Lambda_{24}}
     =529920\,\chi_{12}
     \]
     exactly for all \(T\) with \(a,c\le2\); \(\chi_{12}\) from Streng’s formula,
     Hecke eigenvalues \(T(2)=2784,T(3)=107352\).
5. **Track 4 high-\(k\) semiclassical scattering (`track4-semiclassical.md`,
   `round32_semiclassical_poles.json`): H4A falsified; unitarity passes, pole
   stability only ~1e-5.**
   - Solver: dispersion-free spectral boundary-integral/DtN mode matching on the square
     cavity with semi-infinite rigid waveguide ports, reaching \(kL=300\) (window edge
     300.419).
   - S-matrix unitarity: `max ||S_norm^H S_norm − I|| = 2.396e-14 < 1e-10` over 44 cases;
     reciprocity max `2.308e-14`; exact discrete flux-conservation proof in report.
   - Pole stability: max relative shift `6.487e-5` (`M→1.5M` alone) and `7.719e-5`
     (combined with margin 30→45) over 668 production poles — not `1e-10`; due to
     aperture-edge \(r^{2/3}/r^{-1/3}\) singularity.
   - \(\gamma_{\min}(k)\) ranges `0.00485..0.04886` (3-aperture) and
     `0.00366..0.03036` (matched single). Every band is at least 4.1× below smallest PR gap
     \(\Delta_5=0.202106887\); nearest-PR relative deviation `75.82%..98.19%`; for \(k\ge200\)
     the relative spread is `85.7%` (3-ap) and `118.8%` (single): no stabilization or
     convergence to a PR gap.
   - Validation: closed-cavity residual `6.16e-15`; full-port no-resonance 0 roots;
     Round-31 FD-PML cross-check 19/19 3-aperture seeds (median relative difference
     `1.805e-3`).

## 1. Corrections / errata (also in ERRATA.md §15)

- Baseline directive issues listed above (Z_T(2), D=5, δ, D71, C8, P4, GKP labels,
  Hermite wording, Weyl/W_no-run semantics, Track-4 threshold).
- H1A/H1B: cusp removal falsifies the "β=δ(W)" hypothesis; BGS gaps shrink, not widen.
- H3A: E8 low-loss advantage does not translate into higher fixed-LE threshold; all
  reported threshold shifts negative for E8 vs A2 under hard/soft models.
- H3B: S8 vanishing holds; weight10/12 extracted with exact constants `-80640` and
  `529920`.
- H4A: no convergence of \(\gamma_{\min}\) to PR gap; unitarity passes but pole stability
  is only \(O(10^{-5})\).
- Lean: all builds pass, but many theorems are finite/algebraic; `SymplecticHermiteLadder`
  encodes Leech invariants as cited data, and `E8Lattice` only bounds shortest \(\le\sqrt2\)
  as noted in ERRATA.

## 2. Artifacts

- Reports: `round32/{baseline-audit,track1-phase-weyl,lean-track2,track3-gkp-siegel,track4-semiclassical}.md`
- Scripts/outputs: `experiments/pythagorean_zeta_round32_{phase_weyl,gkp_siegel}.py`,
  `experiments/round32_semiclassical_scattering.py`,
  `experiments/output_round32_*`, `experiments/round32_phase_weyl.json`,
  `experiments/round32_semiclassical_poles.json`
- New Lean: `lean/prove2me-bridge/Prove2meBridge/NonAbelianTraceCancellation.lean`;
  `lean/berggren-zeta/BerggrenZeta/{QuaternionX014,SymplecticHermiteLadder}.lean`
- Audit: `experiments/round32_audit.py` → `output_round32_audit.txt` (71/71 PASS)
- `~/lean`: untouched.

## 3. Next steps (Round 33)

1. Investigate the true Weyl exponent for the cusp-free SFT (maybe need higher T than100/N>64,
   or distinguish zero-counting from resonance-counting; current β range disagreement is
   stark).
2. Formalize genus-2 Siegel theta coefficients / harmonic extraction in Lean if feasible;
   or write a focused note on \(\chi_{10},\chi_{12}\) identities.
3. Revisit soft-syndrome GKP model: optimize LLR mapping, test whether any threshold flip
   occurs vs A2 under realistic noise; reconcile 4-mode E8 vs 7-qubit Steane layout.
4. High-k scattering: improve edge singularity handling (graded meshes / singular basis) to
   get pole stability <1e-10; test whether a different cavity (hyperbolic multi-disk) maps
   cleaner to the Ruelle/Selberg gap.
5. Consider a Lean formalization of `FiniteAbelianPoleCancellation` at analytic interface
   (currently finite algebra); fix duplicate §11 numbering in ERRATA.
