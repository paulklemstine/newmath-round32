# prove2me-bridge

Standalone Lean 4.33.1 bridge between selected Prove2me platform theorems and the
newmath project. Mathlib is reused read-only from
`/home/raver1975/prove2me_workspace/.lake/packages/mathlib`
(Mathlib commit `0df444a360eaa60ab8c11dca51a86af692955474`).

## Integrated Prove2me theorems

| Platform theorem | theorem_id | Accepted submission_id |
|---|---|---|
| `BinaryQuadraticForm.formClasses_equiv_idealClasses` | `475e0f86-54a9-4223-803d-761d10de21e3` | `325ded7d-d12a-4fc8-959e-6b6247359b62` |
| `BinaryQuadraticForm.card_automorphs` | `91b6fe9c-c596-4c60-a866-47e157060723` | `59f90cd9-dafa-4daf-aec0-40a6ba30917c` |
| `BinaryQuadraticForm.existsUnique_reduced_and_finite` | `fb451f8d-6e7d-4548-bead-36fb1b7dc088` | `6874fb20-ce0f-48c4-b9ab-ad0fd08086e8` |
| `FractionalTorusHeatTrace.shortestNonzeroLength_pos_and_le` | `f51c6b41-4567-5454-a039-89f71e554a69` | `536d5d1c-05ee-4d5a-ba05-8ce01e966d3a` |
| `FractionalTorusHeatTrace.epsteinZeta_summable_and_bound` | `6b58c34d-efc1-58e5-8e2f-31646f247d39` | `d48d456b-d6c0-4557-84f1-e4fda4657ad7` |
| `RationalLargeSieve.primitive_detector` | `18a07704-7716-5608-af60-567b7542fae8` | `f57620ba-df56-47dc-bd9c-b1f685e9f68a` |

Each theorem URL is `https://prove2.me/api/v1/theorems/<theorem_id>`. Provenance
headers with the IDs and source citations are included at the top of every copied file.
Definition sources are copied verbatim into `Definitions/`; accepted proof sources are
copied into `Prove2meBridge/` with only the final `theorem solution` renamed to the
platform theorem name (plus one redirected import in
`Prove2meBridge/FractionalTorusHeatTrace.lean`). No `sorry`/`admit` or extra axioms
are used.

## Newmath corollaries

`Prove2meBridge/NewmathLinks.lean` specializes the platform results:

- `NewmathBridge.gaussDedekind_D_neg20` and `NewmathBridge.gaussDedekind_D_neg23`:
  Gauss–Dedekind correspondence for `D = -20` (`h = 2`) and `D = -23` (`h = 3`).
- `NewmathBridge.reducedForms_D_neg20` and `NewmathBridge.reducedForms_D_neg23`:
  exact reduced-form finsets for `D = -20` and `D = -23`.
- `NewmathBridge.epsteinZeta_stdLattice2_two_mul`: Epstein-zeta summability,
  positivity and tail bound for the 2D square lattice at argument `2s`, `s > 1`.
- `NewmathBridge.mobius_coprime_detector_2_3` and
  `..._2_4`: Möbius primitivity detector at `gcd = 1` and `gcd = 2`.
- `NewmathBridge.E8_shortest_vec_dominance`: the explicit Bourbaki `E_8` root
  lattice `E8Lattice` has `0 < shortestNonzeroLength E8Lattice`, shortest
  length `≤ √2` (attained by a root of squared norm `2`), and shortest length
  is a lower bound for the norm of every nonzero lattice vector; corollary
  `normShellCount_eq_zero_of_lt_shortest`: no lattice vectors of norm `r`
  when `0 < r < shortestNonzeroLength`, and `E8_root_exists`: a nonzero root
  of norm `√2` exists in `E8Lattice`.
- `NewmathBridge.E8_epsteinZeta`: Epstein-zeta summability, positivity and
  shortest-length tail dominance for `E_8` at every `s > 8`.
- `NewmathBridge.gaussianPrimitiveCount_eq_mobiusSum`: the
  `RationalLargeSieve.coprime_detector` Möbius sum over Gaussian norm
  representations `x² + y² = N` equals the primitive Berggren parameter count
  (coprime `(m,n)` pairs with `m² + n² = N`).

`Prove2meBridge/GenericPoleCancellation.lean` adds the general finite cyclic
group character orthogonality and pole-cancellation theorem:

- `GenericPoleCancellation.character_orthogonality`: for `C_n` (`n ≥ 2`), any
  nontrivial character `χ : Multiplicative (ZMod n) →* ℂˣ` satisfies
  `(∑ g, (χ g : ℂ)) * R = 0` for every common residue `R`, proved via
  `GenericPoleCancellation.character_sum_zero` and Mathlib's
  `sum_hom_units_eq_zero`.
- `GenericPoleCancellation.cyclic_character_sum_zero`,
  `cyclic_cos_sum_zero`: the concrete additive character
  `ζ_n = exp(2πi/n)` and `AddChar.zmodChar` give vanishing character and
  cosine sums on `ZMod n`.
- `GenericPoleCancellation.odd_cosine_combination`: for odd `n = 2m+1` and
  `n ∤ j`, `1 + 2∑_{r=1}^m cos(2πjr/n) = 0`.
- `GenericPoleCancellation.CyclicFormModel`, `model_character_orthogonality`,
  `model_odd_cosine_pole_cancellation`: finite models carrying a negative
  discriminant, order `n ≥ 2`, and a reduced primitive BQF set of cardinality
  `n`; five concrete models `modelD5`, `modelD23`, `modelD31`, `modelD47`,
  `modelD71` (discriminants `-20, -23, -31, -47, -71`, orders
  `2, 3, 3, 5, 7`) and corollaries
  `D5_character_pole_cancellation` … `D71_character_pole_cancellation`,
  `D5_cosine_pole_cancellation` … `D71_cosine_pole_cancellation`,
  `five_models_summary`.  This is finite-group algebra only, not an analytic
  zeta proof.

## Round 31 Track 2 addition: finite abelian pole cancellation

`Prove2meBridge/FiniteAbelianPoleCancellation.lean` generalizes
`GenericPoleCancellation.lean` from cyclic `C_n` to an arbitrary finite abelian
group `G` (`[CommGroup G] [Fintype G]`):

- `FiniteAbelianPoleCancellation.exists_ne_one_of_ne_one`: if `χ : G →* ℂˣ` is
  nontrivial then `∃ g0, χ g0 ≠ 1`.
- `FiniteAbelianPoleCancellation.character_sum_zero`: for nontrivial
  `χ : G →* ℂˣ`, `(∑ g : G, (χ g : ℂ)) = 0` (via Mathlib's
  `sum_hom_units_eq_zero`).
- `FiniteAbelianPoleCancellation.geometric_sum_zero` and
  `character_values_geometric_sum_zero`: the explicit geometric series
  `∑ k ∈ Finset.range (orderOf g0), ((χ g0 : ℂ) ^ k) = 0` over the cyclic
  subgroup generated by a witness `g0` with `χ g0 ≠ 1`.
- `FiniteAbelianPoleCancellation.character_pole_cancellation` and
  `class_sum_residue_zero`: `(∑ g, (χ g : ℂ)) * R = 0` and
  `∑ g, (χ g : ℂ) * R = 0` for any common residue `R : ℂ`.
- Concrete instantiations:
  * cyclic `C_n = Multiplicative (ZMod n)` (`n ≥ 2`):
    `cyclic_character_pole_cancellation`, `one_ne_zero_zmod`,
    `cyclic_additive_character_sum_zero`, `cyclic_additive_pole_cancellation`;
  * biquadratic genus group `C_2 × C_2 = ZMod 2 × ZMod 2`: explicit additive
    characters `addChar2`, `prodChi1`, `prodChi2`, `prodChi12` and
    multiplicative characters `chiC2C2_1`, `chiC2C2_2`, `chiC2C2_12`, with
    nontriviality, zero-sum, and pole-cancellation theorems for each;
  * `BiquadraticFormModel` with `modelD84` (discriminant `-84`, forms
    `[1,0,21],[2,2,11],[3,0,7],[5,4,5]`) and `modelD120` (discriminant
    `-120`, forms `[1,0,30],[2,0,15],[3,0,10],[5,0,6]`), each of cardinality
    `4`, and `model_character_pole_cancellation`.

`Prove2meBridge/NewmathLinks.lean` re-exports
`NewmathBridge.finite_abelian_character_pole_cancellation`,
`NewmathBridge.biquadratic_chi1_pole_cancellation`, and
`NewmathBridge.biquadratic_models_summary`.

## Build and axiom check

```bash
cd ~/newmath/lean/prove2me-bridge
lake build
lake env lean scripts/check_axioms.lean
```

All 93 checked declarations (including the Round 32 additions) depend only on
the standard axioms `[propext, Classical.choice, Quot.sound]` (or a subset).

## Round 32 Track 2 addition: non-abelian trace cancellation

`Prove2meBridge/NonAbelianTraceCancellation.lean` generalizes Round 31's
finite-abelian character orthogonality to arbitrary finite non-abelian groups:

- `NonAbelianTraceCancellation.HasNoInvariantVector ρ`:
  `∀ v : Fin n → ℂ, (∀ g : G, ρ g *ᵥ v = v) → v = 0` for
  `ρ : G →* Matrix (Fin n) (Fin n) ℂ`, with `[Group G] [Fintype G]`.
- `group_average_mulVec_eq_zero`: `(∑ g, ρ g) *ᵥ v = 0` for every `v`.
- `group_average_eq_zero`: `(∑ g : G, ρ g) = 0` (the group average matrix is
  identically zero; no division by `|G|` is needed).
- `trace_sum_eq_zero`: `(∑ g : G, Matrix.trace (ρ g)) = 0`.
- `trace_mul_residue_zero (R : ℂ)`:
  `(∑ g : G, Matrix.trace (ρ g)) * R = 0` for any common residue `R`.
- Explicit non-abelian instantiation for `S₃ = Equiv.Perm (Fin 3)`: the
  standard two-dimensional irreducible representation on the sum-zero
  subspace of `ℂ³` in the basis `(e₀-e₂, e₁-e₂)`:
  `s3Coeff`, `s3MatZ`, `s3MatC`, `rhoS3`, `rhoS3_swap01`,
  `rhoS3_swap02`, `s3_noncommutative`, `rhoS3_invariant_free`,
  `s3_group_average_eq_zero`, `s3_trace_sum_zero`,
  `s3_trace_mul_residue_zero`.
- `NewmathBridge` re-exports `nonabelian_group_average_eq_zero`,
  `nonabelian_trace_sum_zero`, `nonabelian_trace_mul_residue_zero`,
  `s3_invariant_free`, `s3_group_average_eq_zero`, `s3_trace_sum_zero`,
  `s3_trace_mul_residue_zero`.
- Honest scope: finite-dimensional complex linear algebra only; the common
  factor `R` is an abstract parameter with no analytic zeta interpretation.

All checked declarations in both projects depend only on the standard axioms
`[propext, Classical.choice, Quot.sound]` (or a subset); no `sorry`, `admit`,
`native_decide` or new `axiom` occurs in any Round 32 module.
