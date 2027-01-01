import BerggrenZeta.Defs
import BerggrenZeta.Summability
import BerggrenZeta.EulerProduct
import BerggrenZeta.FiniteProduct
import BerggrenZeta.ClosedForm
import BerggrenZeta.TreeZeta
import BerggrenZeta.OrientedArea
import BerggrenZeta.BoundaryCorrection
import BerggrenZeta.PerronKernel
import BerggrenZeta.ParabolicSubmonoid
import BerggrenZeta.TwinForestD5
import BerggrenZeta.CubicForestD23
import BerggrenZeta.DihedralForestD47
import BerggrenZeta.DihedralForestD71
import BerggrenZeta.E8HarmonicDelta
import BerggrenZeta.InducedJumpMap
import BerggrenZeta.E8HarmonicTower
import BerggrenZeta.QuaternionX011
import BerggrenZeta.QuaternionX014
import BerggrenZeta.SymplecticHermiteLadder

/-!
# The Berggren-tree zeta function

A Lean 4 formalization of the closed form for the Berggren-tree Dirichlet series:
for `Re s > 1`,
`∑' n, g n * n^(-s) = ζ(s) L(s,χ₄) / ((1 + 2^{-s}) ζ(2s))`,
where `g n = 2 ^ (number of distinct prime factors of n)` if all prime factors of `n`
are `≡ 1 (mod 4)`, and `g n = 0` otherwise.

Main theorem: `BerggrenZeta.berggren_closed_form`.

The combinatorial identification of `g` with the Berggren tree (`2 Z(s) + 1`, where
`Z(s)` is the tree zeta function) is discussed in the accompanying paper; the analytic
identity is formalized here.
-/

/-! ### Round 26 additions

* `BerggrenZeta.ParabolicSubmonoid.parabolic_height_summable`: absolute convergence
  of `∑_w c(w)^(-49/50)` over the parabolic submonoid `{A,C}*` (Round-27 improved
  to `19/20`; see below).
* `BerggrenZeta.TwinForestD5`: finite class-group Fourier identity for the
  class-labelled `D=5` difference (not a two-forest geometric theorem).
-/

/-! ### Round 27 additions

* `BerggrenZeta.Parabolic.parabolic_height_summable`: improved explicit bound
  `σ₀ = 19/20 < 1` for summability over `{A,C}*` (with the Round-26 `49/50`
  statement retained as `parabolic_height_summable_49_50`).
* `BerggrenZeta.CubicForestD23`: finite coefficient symmetry `Z_Q2 = Z_Q3`,
  signed/class-character coefficient identity for `D = -23`, and cubic
  character orthogonality (no analytic `L`-function or residue claimed).
-/


/-! ### Round 28 additions

* `BerggrenZeta.DihedralForestD47`: finite `D = -47` reflection symmetries
  `Z_{Q2+} = Z_{Q2-}`, `Z_{Q3+} = Z_{Q3-}`, golden-ratio pole-residue
  cancellation `1 + (phi - 1) - phi = 0` with Galois conjugation, and finite
  `C_5` character orthogonality / symmetric combination algebra (no analytic
  `L`-function identification or residue theorem claimed).
* `BerggrenZeta.E8HarmonicDelta`: corrected degree-8 Gegenbauer polynomial
  `C8` and a genuine Fréchet Laplacian proof `zonal8_harmonic`; conditional
  root-shell computation `e8_root_shell_P8_ne_zero` (`P8(v) = 144` from the
  inner-product multiplicities `(126,56,56,1,1)`) and zonal shell sum
  `P8ZonalShell_eq_103680` (explicit 240-root set not constructed).
-/


/-! ### Round 29 additions

* `BerggrenZeta.InducedJumpMap`: integer matrices `M_A = [[2,-1],[1,0]]`,
  `M_C = [[1,2],[0,1]]`, nilpotent parts `N_A = M_A - 1`, `N_C = M_C - 1`
  with `N_A^2 = N_C^2 = 0`, the induction formulas `M_A^k = 1 + k • N_A`
  and `M_C^k = 1 + k • N_C` (`MA_pow`, `MC_pow`), their explicit entries
  (`[[k+1,-k],[k,1-k]]`, `[[1,2k],[0,1]]`), entrywise `p`-periodicity
  `MA_pow_modEq`, `MC_pow_modEq` (`M_A^p ≡ M_C^p ≡ 1 [ZMOD p]`), exact
  derivatives of `gA k x = 1 - (1-x)/(1+k(1-x))` and `gC k x = x/(1+2kx)`
  (`hasDerivAt_gA`, `hasDerivAt_gC`, `deriv_gA_Icc`, `deriv_gC_Icc`), and
  uniform hyperbolicity on the blocks (`deriv_gA_le`: `≤ 9/25`,
  `gA_mem_Icc`: `∈ [1/2,1]` on `[0,1/3]` for `k ≥ 1`; `deriv_gC_le`:
  `≤ 1/4`, `gC_mem_Icc`: `∈ [0,1/3]` on `[1/2,1]` for `k ≥ 1`), sharp at
  `k = 1` (`deriv_gA_one_sharp`, `deriv_gC_one_sharp`).
* `BerggrenZeta.E8HarmonicTower`: Gegenbauer coefficients `c k m` and the
  coefficient recurrence (`c_recurrence`, `c_recurrence_directive`), zonal
  polynomials `Z` / `Zpoly` with `eval_Zpoly`, formal 8D Laplacian
  `laplacianPoly`, and the general-`k` harmonicity theorem
  `laplacianPoly_Zpoly` (and `eval_laplacianPoly_Zpoly`) for every `k : ℕ`
  and unit `u`; the explicit degree-12 polynomial `C12` with
  `C12_eq_sum`, and the conditional E8 root-shell witness
  `shellSum12_eq : shellSum12 R v = 1053696`, `e8_shell_P12_ne_zero`
  (explicit 240-root set and distribution not constructed here).
-/

/-! ### Round 30 additions

* `BerggrenZeta.DihedralForestD71`: finite `D = -71` reflection symmetries
  `Z_{Q2+} = Z_{Q2-}`, `Z_{Q3+} = Z_{Q3-}`, `Z_{Q4+} = Z_{Q4-}`, the exact
  heptagonal cosine cancellation
  `1 + 2 cos(2πj/7) + 2 cos(4πj/7) + 2 cos(6πj/7) = 0` for `j ∈ {1,2,3}`,
  and finite `C_7` character algebra (no analytic `L`-function identification or
  residue theorem claimed).
-/

/-! ### Round 31 additions

* `BerggrenZeta.QuaternionX011`: explicit integral quaternary norm forms `Q0`,
  `Q1` for the maximal order in `B_{11,∞}`, exact sum-of-squares positive
  definiteness, exact representation counts at `n = 1,2,3,4`, the normalized
  difference `(r_Q0 - r_Q1)/4 = (1,-2,-1,2)` matching the leading coefficients
  of `f11 = η² η11²`, and the formal common-Eisenstein / `C_2`
  pole-residue cancellation statement (no analytic Eisenstein theorem claimed).
-/

/-! ### Round 32 additions

* `BerggrenZeta.QuaternionX014`: explicit level-14 Eichler-order norm forms
  `Q14_0`, `Q14_1`, exact sum-of-squares positive definiteness, exact
  representation counts at `n = 1,2,3,4`, the exact theta difference
  `(6,-6,-12,6) = 6 f14` and normalized difference `(1,-1,-2,1)` matching
  `f14 = η(τ)η(2τ)η(7τ)η(14τ)`, plus formal common-Eisenstein / `C_2`
  residue cancellation (no analytic Eisenstein theorem claimed).
* `BerggrenZeta.SymplecticHermiteLadder`: exact real chain
  `1 < 2/√3 < √2 < 2 < 4`, explicit Gram matrices/determinants for
  `Z², A₂, D₄`, the E₈ Bourbaki-root sum-of-squares certificate, minimal
  norm-squared certificates for `Z², A₂, D₄, E₈`, Hermite invariants
  `1, 2/√3, √2, 2, 4`, and encoded (cited) E₈ determinant/Leech data.
-/
