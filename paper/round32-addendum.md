# Round-32 addendum: cusp-free Weyl/BGS, Lean non-abelian/X0(14)/Hermite, soft-syndrome GKP/Siegel, high-k scattering

**Date:** 2026-12-31. All files under `~/newmath`; `~/lean` untouched. Complete reports in
`round32/`; mandatory audit `experiments/round32_audit.py` passed **71/71** checks
(`experiments/output_round32_audit.txt`).

## 1. Baseline corrections

`round32/baseline-audit.md` (163/163 checks) confirms:
- \(Z_{\mathcal T}(2)=0.056840309066158244\ldots\), not `0.05684015`.
- \(D=5\) difference not entire; `2L(s,χ−4)L(s,χ5)/[(1−2^{−s})(1+5^{−s})ζ(2s)]`, finite
  at \(s=1\) (`0.6850171051`), pole at \(s=2πi/\log2\).
- \(\delta_{AC}=0.8289509286538317\), not `0.703`; `ParabolicSubmonoid.lean` proves only
  `Summable height^{-(19/20)}` (upper bound \(\le19/20\)), no lower bound/two-sided bracket.
- \(D=71\) Q3/Q4 order is swapped relative to class-group powers; ascending weights in
  listed order give 9 Hecke violations for \(p\le19\); one LMFDB orbit `71.1.b.a`,
  \(\mathrm{Cl}=C_7\), \(\mathrm{Gal}=D_7\).
- `GenericPoleCancellation` is already stated for arbitrary finite groups, not just cyclic.
- \(P_8(v)=103680\) is the zonal root value; the theta shell coefficient is
  `240·103680=24,883,200`.
- **New erratum:** Round-31 GKP code printed \(P_L(A_2)/P_L(E_8)\) as “E8/A2 ratio”; the
  directive’s “max 1.6421, ideal 6.5104” is inverted. True \(E_8/A_2\) error ratios are
  `0.6088` and `0.1536`.
- Hermite values `1, 2/√3, √2, 2, 4` are ordinary Hermite invariants
  \(\gamma=\min\|v\|^2/\mathrm{covol}^{2/d}\), not “symplectic”; their ordering does not
  determine GKP error ordering.
- Track-1 `W_no_run` is a subshift, not a monoid; its SFT attractor is uniformly
  contracting with \(\delta\approx0.3980730\), but the ambient group remains
  \(\Gamma_\theta\).
- Track-4: \(kw_{\min}/(2π)=kL/(40π)\approx2.39\) at \(kL=300\), not \(\gg1\); 10
  cells/\(\lambda\) needs ~477 panels.

## 2. Track 1 — phase Weyl / cusp-free BGS

From `round32/track1-phase-weyl.md`, `experiments/round32_phase_weyl.json`:
- Exact Hausdorff dimensions (agree N=32/48/64 to ≤3.3e−16):
  \[
  \delta_{AC}=0.828950928653832,\quad
  \delta_{AB}=0.719498024836644,\quad
  \delta_{\text{no-run}}=0.398073004662983.
  \]
- \(\rho_L(1)=0.352652,0.337323,0.139847\) — no \(s=1\) pole; no-run operator entire in
  \(s\) (\(\rho_L(1/2)=0.709283\)).
- H1A stabilised roots:
  - W_AC: 50 unique accepted from 51 raw (90 stability + 8 residual failures);
    [10,100] \(\beta=0.982613\pm0.038893\); complete stabilized [10,49]
    \(\beta=1.490546\pm0.022501\).
  - W_AB: 94 unique accepted (15 stability failures); [10,100]
    \(\beta=1.742969\pm0.019405\), \(R^2=0.98909\).
  - W_no_run: 17 unique accepted (2 stability failures); [10,100]
    \(\beta=0.825752\pm0.019040\), \(R^2=0.95482\); stabilized [10,64]
    \(\beta=0.874176\pm0.028754\).
  - Conclusion: H1A falsified — removing cusps does not put \(\beta\) on \(\delta(W)\).
- H1B (all winners stable, |Δs48→64|≤1.25e−16):
  Δ (W_no_run vs W_AC) = p=5: 0.126680966 vs 0.202106887; p=7: 0.099447425 vs
  0.234314870; p=11: 0.073074301 vs 0.235746694; p=13: 0.082270579 vs 0.223647665;
  p=17: 0.113342675 vs 0.236423899. Gaps shrink roughly with δ; H1B widening not supported.

## 3. Track 2 Lean

- `Prove2meBridge/NonAbelianTraceCancellation.lean`: for arbitrary finite `G` and
  `ρ : G →* Matrix (Fin n) (Fin n) ℂ` with no invariant vector, proves
  `(∑ g, ρ g) = 0`, `trace_sum_eq_zero`, `trace_mul_residue_zero`; explicit 2D irrep of
  \(S_3\) with `rhoS3_invariant_free`, `s3_group_average_eq_zero`, `s3_trace_sum_zero`,
  `s3_trace_mul_residue_zero`, `s3_noncommutative`.
- `BerggrenZeta/QuaternionX014.lean`: forms `Q0,Q1`; SOS completions; counts
  `Q0=(6,0,6,6)`, `Q1=(0,6,18,0)`; `thetaDiff=(6,-6,-12,6)=6f14`;
  `normalizedDiff=(1,-1,-2,1)`; algebraic common-Eisenstein/\(C_2\) cancellation.
- `BerggrenZeta/SymplecticHermiteLadder.lean`: exact \(1<2/\sqrt3<\sqrt2<2<4\);
  Gram determinants for \(\mathbb Z^2,A_2,D_4,E_8\) Cartan; positivity/minimal norms;
  Hermite invariants `1,2/√3,√2,2,4`; Leech invariants as cited data.
- Builds: berggren-zeta 8047 jobs, prove2me-bridge 8730 jobs; axiom checks exit0 (195 and
  93 declarations), standard axioms only; no forbidden tokens.

## 4. Track 3 — soft-syndrome GKP+Steane and genus-2 Siegel theta

From `round32/track3-gkp-siegel.md, output_round32_gkp_siegel.txt`:
- H3A soft MAP beats hard syndrome-only control in all 28 cells (ratios 1.33–3.61 E8,
  2.10–3.30 A2); constant-LLR control equals hard decoding exactly. E8 positive dB only at
  low loss: Δ=0.20 hard ANY dB +6.154 [+2.800,+9.508] at γ=.02, −0.715 at γ=.08; crossing
  between .06/.08 (Δ=.20) and .04/.06 (Δ=.25). H3A threshold claim falsified: all fixed-LE
  shifts negative, e.g. LE_ANY=.01, Δ=.20: hard γ_th(E8)=.08629 vs A2 .09415
  (shift −.00786 [−.00980,−.00620]); soft .10267 vs .12435
  (shift −.02168 [−.02386,−.01910]).
- H3B: weight-8 exact vanishing for all 76 T with 0≤a,c≤3 (0 mismatches). Weight 10:
  explicit harmonic \(P\) gives
  \(\Theta_{E8⊕E8,P}^{(2)}=-80640\chi_{10}\) over all 75 nonzero T, a,c≤3 (invariant
  harmonic dims 1 vs 0); χ10 Borcherds cross-check 0 mismatches; Hecke T2=240, T3=21960.
  Weight 12:
  \(15\Theta_{D24+}-23\Theta_{E8^3}+8\Theta_{\Lambda24}=529920\chi_{12}\)
  for a,c≤2; χ12 Streng formula; Hecke T2=2784, T3=107352.

## 5. Track 4 — high-k semiclassical scattering

From `round32/track4-semiclassical.md`, `round32_semiclassical_poles.json`:
- Spectral boundary-integral/DtN solver to \(kL=300\).
- Unitarity: max \(\|S_{\rm norm}^\dagger S_{\rm norm}-I\|=2.396\times10^{-14}<10^{-10}\)
  over 44 cases; reciprocity max 2.308e−14; exact discrete flux conservation proof.
- Pole stability: max relative shift 6.487e−5 (M→1.5M) and 7.719e−5 (with margin 30→45)
  over 668 production poles — not 1e−10; due to aperture-edge singularity.
- H4A falsified: γ_min(k) ranges 0.00485..0.04886 (3-ap) and 0.00366..0.03036 (single);
  every band at least 4.1× below smallest PR gap Δ5=0.202106887; nearest-PR relative
  deviation 75.82%..98.19%; k≥200 relative spread 85.7% (3-ap)/118.8% (single), no
  stabilization or convergence.
- Validation: closed-cavity residual 6.16e−15; full-port no-resonance 0 roots; Round31
  FD-PML 19/19 3-aperture seeds (median relative difference 1.805e−3).
