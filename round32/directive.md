# Round 32 Master Context & Execution Directive — paulklemstine/newmath

Mission: strict scientific method: falsifiable hypotheses, controlled numerical experiments with explicit null controls, brutal errata auditing (ERRATA.md), zero-sorry Lean 4 formalizations verified under standard axioms only across both lean/berggren-zeta/ and lean/prove2me-bridge/.

**STRICT scope:** pure mathematics, Lean 4 formal verification, bosonic quantum error correction, and mathematical wave/cavity physics. NO further work on LLM/vector compression or physical/3D-printable acoustic fabrication.

## PART I: CUMULATIVE VERIFIED BASELINE (ROUNDS 1–31)
Inspect existing Round 29–31 scripts, JSON atlases, reports in experiments/, round30/, round31/, lean/berggren-zeta/, lean/prove2me-bridge/ before new code.

1. **Core 2D tree/Gaussian lattice/Rational Scale Principle:**
   - M_A=[[2,-1],[1,0]]=I+N_A, M_B=[[2,1],[1,0]], M_C=[[1,2],[0,1]]=I+N_C; det +1,+1 for A,C; det M_B=-1; N_A²=N_C²=0.
   - Z_{Z[i]}(s)=4ζ(s)L(s,χ_{-4}), Res_{s=1}=π.
   - Z_T(s)=[1/(2(1+2^{-s}))](ζ(s)L(s,χ_{-4})/ζ(2s)−1−2^{-s}); directive prints Z_T(2)=6G/π²−1/2≈0.05684015 (actual 0.056840309066...).
   - Perron leakage M(t;X)=Re(π X^{1/2+it}/(1/2+it))=O(X^{1/2}/(1+|t|)).
   - Rational Scale Principle H→H^α: Z_{H^α}(s)=Z_H(αs), s0→s0/α.

2. **Finite-abelian pole-free class-number forests (Rounds 25–31):**
   - `Prove2meBridge/FiniteAbelianPoleCancellation.lean` (new R31): any finite abelian G (Fintype G, CommGroup G), nontrivial χ:G→C^× has Σ_{g∈G} χ(g)=0, hence Σ χ(g)R=0 cancels shared s=1 pole residue; explicit C2×C2 and C_n instances.
   - D=5: directive says Z_F1−Z_F2=2L(s,χ_{-4})L(s,χ_5) (entire; genus). [Audit: actual class-labelled difference includes local/ζ(2s) factors, not entire; TwinForestD5.lean is finite Z/2 algebra.]
   - D=23: ½(Z_Q1−Z_Q2)=L(s,η(τ)η(23τ))∈S1(Γ0(23),χ_{-23}).
   - D=31: L(s,f31)∈S1(Γ0(31),χ_{-31}).
   - D=47: golden-ratio 1+(φ−1)−φ=0 → f47^(1,2)∈S1(Γ0(47),χ_{-47}).
   - D=71: Q1=x²+xy+18y², Q2±=2x²±xy+9y², Q3±=3x²±xy+6y², Q4±=4x²±3xy+5y²; heptagonal 1+2cos(2π/7)+2cos(4π/7)+2cos(6π/7)=0 → three conjugate weight-1 D7 newforms in S1(Γ0(71),χ_{-71}).

3. **Thin-group parabolic dynamics, induced jump map, Weyl atlas, large-p BGS (Rounds 25–31):**
   - Möbius IFS: g_C=x/(1+2x) ([0,1/3]), g_B=1/(2+x) ([1/3,1/2]), g_A=1/(2−x) ([1/2,1]). Directive says two-sided Lean Hausdorff bracket δ_AC≈0.703<1. [Audit: actual δ_AC=0.8289509287±2e-9; Lean proves only upper bound Summable height^{-(19/20)}, no lower bound/bracket.]
   - InducedJumpMap.lean: M_A^k=I+kN_A, M_C^k=I+kN_C, p-periodicity, derivatives (g_A^k)'≤9/25 on [0,1/3], (g_C^k)'≤1/4 on [1/2,1].
   - Round31 Weyl/BGS: N∈{32,48,64}, T≤100, 149 strip candidates, 51 accepted, 90 fail |s48−s64|<1e-6 (all Im>50), 8 residual; fits [10,100] β=0.996028±0.039009 R²=.87988; [10,49] β=1.502629±.021650 R²=.99217; not established. p=17,19,23 Δ=0.236423899,0.232305172,0.240242683 (K_EM=4); floor 0.202106887 at p=5.
   - Selberg lengths: even-B det+1 2 arccosh(|tr|/2); odd-B det−1 2 arcsinh(|tr|/2).

4. **Higher-dimensional lattices (Rounds 25–31):**
   - Hurwitz Z_H(s)=24(1−2^{1−s})ζ(s)ζ(s−1); P4→S11/2(Γ0(4)); Tunnell criterion.
   - E8: Z_E8(s)=240ζ(s)ζ(s−3); (1/720)(Z_{E8^3}−Z_Λ24)=L(s,Δ); E8 harmonics C_k^(3), C8(t)=11520t^8−16128t^6+6720t^4−840t²+15; P8(v)=103680 on shell n=1; tower k8,12,14,18,20 (S24 over Q(√144169)), k24 (S28 over Q(√18209)).
   - Leech shell n=2 196560, n=3 16773120 (99.976% of 2^24, spherical 11-design).
   - Weight-2 X0(11) Lean QuaternionX011.lean; Python X0(14),X0(15): Θ(Q14_0)−Θ(Q14_1)=6f14, Θ(Q15_0)−Θ(Q15_1)=4f15 through q^30.
   - Lossy/finite-energy GKP (Round31): envelope exp(−Δ² n) → variance sinh(2Δ²)/4; loss adds cosh²(Δ²)γ/(2(1−γ)); base σ0=0.25; H3A falsified for E8 (max E8/A2=1.6421; ideal 6.5104), Leech >10× only at small γ (γ10=0.025019 at Δ=.20; none at Δ=.30); Hermite ladder 1<2/√3<√2<2<4.

5. **2D open-cavity wave physics (Rounds 30–31):**
   - Round31 3-aperture (1/20,1/6,1/15; total17/60) vs matched single 17/60: H4A falsified; G_max 3-ap=0.07901 vs matched single 0.09685; PR deviations 60.91% vs 52.08%; passivity/energy conservation checked.

6. **Lean inventory (28 modules):**
   - `lean/berggren-zeta/BerggrenZeta/` (18): Defs, Summability, FiniteProduct, EulerProduct, ClosedForm, OrientedArea, TreeZeta, BoundaryCorrection, PerronKernel, TwinForestD5, CubicForestD23, ParabolicSubmonoid, DihedralForestD47, DihedralForestD71, E8HarmonicDelta, InducedJumpMap, E8HarmonicTower, QuaternionX011.
   - `lean/prove2me-bridge/Prove2meBridge/` (10): Basic, BinaryQuadraticForm, BinaryQuadraticFormCard_automorphs, BinaryQuadraticFormExistsUnique_reduced_and_finite, FractionalTorusHeatTrace, FractionalTorusHeatTraceShortest, RationalLargeSieve, GenericPoleCancellation, FiniteAbelianPoleCancellation, NewmathLinks.

## PART II: ROUND 32 EXECUTION TRACKS (PRIORITY ORDER)

### Track 1 (Priority 1 — Thin-Group Hyperbolic Dynamics): Parabolic vs Cusp-Free Convex-Cocompact Fractal Weyl Law & BGS Phase Diagram
Deliverables: `experiments/pythagorean_zeta_round32_phase_weyl.py`, `experiments/output_round32_phase_weyl.txt`, `experiments/round32_phase_weyl.json`.
- **H1A:** Compare three Berggren sub-monoids up to T=100 (cross-validated at Chebyshev N∈{32,48,64}, |Δs_{48→64}|<1e-6):
  * W_AC={A,C}* (two parabolic cusps; baseline `round31_weyl_resonances.json`);
  * W_AB={A,B}* (one parabolic cusp A, one hyperbolic branch B);
  * W_no-run = subshift forbidding runs A^3 and C^3 (directive calls it strictly convex-cocompact, zero parabolic cusps, finite Markov transfer matrix on allowed transitions).
  Test whether removing parabolic cusps in W_no-run shifts empirical Weyl exponent β in N(σ0,T)~C T^β cleanly onto Hausdorff dimension δ(W_no-run).
- **H1B:** Compute congruence spectral gap Δ_p(W_no-run)=δ(W_no-run)−σ1(p) across p∈{5,7,11,13,17} and compare against parabolic W_AC to determine whether removing parabolic cusps widens/stabilizes BGS gap.
- **Falsification:** report R², 95% CI on β, number of discarded unstabilized roots per sub-monoid, exact comparison β vs δ(W).

### Track 2 (Priority 2 — Dual-Package Lean 4 Formalization): Non-Abelian Trace Cancellation, Composite X0(14), & Symplectic GKP Hermite Ladder
Deliverables: `lean/prove2me-bridge/Prove2meBridge/NonAbelianTraceCancellation.lean`, `lean/berggren-zeta/BerggrenZeta/QuaternionX014.lean`, `lean/berggren-zeta/BerggrenZeta/SymplecticHermiteLadder.lean`. Update `BerggrenZeta.lean`, `Prove2meBridge/NewmathLinks.lean`, both `scripts/check_axioms.lean`.
- **NonAbelianTraceCancellation.lean:** arbitrary finite group G (`Fintype G`, `Group G`, no commutativity): for any finite-dimensional linear representation ρ:G→GL_n(ℂ) with no nonzero G-invariant vector (∀v, (∀g, ρ(g)v=v)→v=0), prove group average P=Σ_{g∈G}ρ(g)=0, hence Σ tr(ρ(g))R=0. Instantiate explicitly for non-abelian 2D irreducible representation of S3.
- **QuaternionX014.lean:** building on QuaternionX011.lean and verified level-14 Eichler-order norm forms from `pythagorean_zeta_round31_gkp_lossy.py`, prove positive-definiteness by sum-of-squares completion, exact representation counts at n=1,2,3,4, and normalized difference (1,−1,−2,1) matching f14(τ)=η(τ)η(2τ)η(7τ)η(14τ) with zero Eisenstein pole residue.
- **SymplecticHermiteLadder.lean:** formally prove exact Hermite-invariant inequalities 1 < 2/√3 < √2 < 2 < 4 together with exact lattice covolume/minimal-norm-squared certifications for Z²,A2,D4,E8,Λ24 (linking E8HarmonicDelta.lean and FractionalTorusHeatTraceShortest.lean).
- Zero sorrys, standard axioms only.

### Track 3 (Priority 3 — QEC & Rank-2 Langlands): Soft-Syndrome Concatenated E8-GKP + Steane Code & Genus-2 Siegel Theta Series (GSp4)
Deliverables: `experiments/pythagorean_zeta_round32_gkp_siegel.py`, `experiments/output_round32_gkp_siegel.txt`.
- **H3A (Analog-syndrome E8-GKP + [[7,1,3]] Steane):** extend Round31 lossy finite-energy GKP simulation; concatenate inner 4-mode E8 GKP (and matched 1-mode A2 control) with outer [[7,1,3]] Steane code, passing continuous Voronoi displacement residual e=x−v_hat_Λ as soft analog likelihood weights to outer decoder. Across Δ_env∈{0.20,0.25} and γ_loss∈[0.02,0.14] (100,000 MC shots per point), test whether soft-syndrome E8-GKP+Steane beats A2-GKP+Steane in logical failure threshold γ_th and measure exact dB/threshold shift.
- **H3B (Genus-2 Siegel modular forms from E8^⊕2 − D16+):** compute genus-2 Siegel theta coefficients r_L^{(2)}(T)=#{(v1,v2)∈L²: ½v1²=a, v1·v2=b, ½v2²=c} for L1=E8⊕E8 and L2=D16+ (both genus-1 theta = E4(τ)²). Verify whether their genus-2 difference Θ_{E8^⊕2}^{(2)}(Ω)−Θ_{D16+}^{(2)}(Ω) is nonzero and proportional to unique weight-8 genus-2 Siegel cusp form (or test harmonic-weighted genus-2 E8 pairs for weight-10 Igusa χ10), verifying exact Saito–Kurokawa/Siegel Hecke relations on small half-integral matrices T=[[a,b/2],[b/2,c]].
- **Falsification:** recall S8(Sp4(Z))={0} while first nonzero genus-2 Siegel cusp form is weight10 χ10. Therefore unweighted Θ_{E8^⊕2}^{(2)}−Θ_{D16+}^{(2)} MUST vanish identically at weight8 (sanity check), whereas degree-2 harmonic-weighted genus-2 theta differences on 16D lattices (or unweighted 24D Niemeier lattice differences at weight12, where dim S12(Sp4(Z))=1, spanned by χ12) MUST isolate χ10 or χ12. Verify both weight-8 vanishing and nonzero weight-10/12 extraction.

### Track 4 (Priority 4 — Mathematical Wave Physics): High-k Semiclassical 2D Open Billiard Scattering (kL∈[50,300]) & Direct Ruelle-Gap Convergence
Deliverables: `experiments/round32_semiclassical_scattering.py`, `experiments/output_round32_semiclassical_scattering.txt`, `experiments/round32_semiclassical_poles.json`.
- **H4A (Crossing diffraction threshold k w_min ≫ 2π):** using dispersion-free boundary-element/S-matrix (or multi-disk hyperbolic billiard) capable of kL∈[50,300] (λ ≪ w_min = (1/20)L), compute complex scattering resonances k_m=Re k_m − i γ_m/2 of the 3-aperture Generation-N=2 Berggren geometry (1/20,1/6,1/15) vs matched-width control 17/60. Test whether semiclassical decay-rate gap γ_min(k) stabilizes as kL crosses diffraction threshold and converges quantitatively toward Pollicott–Ruelle resonance gap from `round31_weyl_resonances.json`.
- **Falsification:** audit S-matrix unitarity S(k)†S(k)=I to <1e-10 and pole stability across boundary refinement M→1.5M. If diffraction dominates or γ_min(k) drifts without converging to Ruelle gap, document exact semiclassical mismatch in ERRATA.md.

## PART III: MANDATORY AUDIT & REPOSITORY HYGIENE
1. Create/run `experiments/round32_audit.py` → `experiments/output_round32_audit.txt` independently verifying:
   - stability (|Δs_{48→64}|<1e-6) of all reported resonances across W_AC,W_AB,W_no-run in `round32_phase_weyl.json`;
   - exact vanishing of unweighted weight8 genus-2 Θ_{E8^⊕2}^{(2)}−Θ_{D16+}^{(2)} AND exact Siegel Hecke/Fourier ratios for weight10 χ10 or weight12 χ12, plus Monte Carlo CIs for soft-syndrome E8-GKP+Steane;
   - real-axis scattering unitarity ||S(k)†S(k)−I||<1e-10 and pole discretization convergence in `round32_semiclassical_scattering.py`.
2. Dual Lean 4 build & axiom audit in both `lean/berggren-zeta/` (now 20 modules) and `lean/prove2me-bridge/` (now 11 modules): 0 sorrys, 0 errors, standard axioms only (propext, Classical.choice, Quot.sound).
3. Brutal errata logging in `ERRATA.md`: every falsified hypothesis, cusp-enhancement anomaly, squeezing-overhead trade-off, semiclassical scattering caveat — never hide negative results.
4. Write `round32/SUMMARY.md` and update `README.md` with concise Round 32 summary table linking all new scripts, outputs, JSON atlases, Lean 4 modules.
