# Round 32 Track 2 Lean report: non-abelian trace cancellation, level-14 forms, and the GKP Hermite ladder

**Date:** 2026-12-31. **Projects:** `~/newmath/lean/prove2me-bridge/` (Lean `v4.33.1`), `~/newmath/lean/berggren-zeta/` (Lean `v4.28.0`). **Boundary:** `/home/raver1975/lean` was not modified; all writes are under `~/newmath`.

## 1. Summary

- Added `Prove2meBridge/NonAbelianTraceCancellation.lean` (206 lines): arbitrary finite group `G` (`[Group G] [Fintype G]`, no commutativity), matrix representation `ρ : G →* Matrix (Fin n) (Fin n) ℂ`, invariant-vector-free predicate `HasNoInvariantVector`, group average `P = ∑ g, ρ g = 0`, trace sum `∑ g, trace (ρ g) = 0`, and `(∑ g, trace (ρ g)) * R = 0` for any `R : ℂ`; explicit non-abelian `S₃ = Equiv.Perm (Fin 3)` standard 2D irreducible representation.
- Added `BerggrenZeta/QuaternionX014.lean` (580 lines): level-14 Eichler-order forms `Q0`, `Q1`, exact sum-of-squares completions, positive definiteness, Schur-complement coordinate bounds, exact representation counts at `n = 1..4`, exact theta difference `(6,-6,-12,6) = 6 f14`, normalized difference `(1,-1,-2,1)`, and purely algebraic common-Eisenstein / `C₂` residue cancellation.
- Added `BerggrenZeta/SymplecticHermiteLadder.lean` (552 lines): exact real chain `1 < 2/√3 < √2 < 2 < 4`; Gram matrices/determinants for `Z², A₂, D₄`; E₈ Bourbaki-root sum-of-squares certificate; minimal norm-squared certificates for `Z², A₂, D₄, E₈`; Hermite invariants `1, 2/√3, √2, 2, 4`; encoded (cited) E₈ determinant and Leech data.
- Updated `BerggrenZeta.lean`, `Prove2meBridge/NewmathLinks.lean`, both `scripts/check_axioms.lean`, both READMEs, and `ERRATA.md` section 13.
- Both `lake build`s exit `0`; both `check_axioms` runs exit `0`; no `sorry`, `admit`, `native_decide`, or new `axiom`; all printed axioms are subsets of `[propext, Classical.choice, Quot.sound]`.
- Raw logs: `~/newmath/round32/output_round32_lean_track2_{bridge,berggren}_{build,axioms}.txt`.

## 2. `Prove2meBridge/NonAbelianTraceCancellation.lean`

Namespace `NonAbelianTraceCancellation`; imports only `Mathlib` (`open Matrix`).

```lean
def HasNoInvariantVector {G : Type*} [Group G] [Fintype G] {n : ℕ}
    (ρ : G →* Matrix (Fin n) (Fin n) ℂ) : Prop :=
  ∀ v : Fin n → ℂ, (∀ g : G, ρ g *ᵥ v = v) → v = 0
theorem group_average_mulVec_eq_zero ... (hρ : HasNoInvariantVector ρ) (v : Fin n → ℂ) :
    (∑ g : G, ρ g) *ᵥ v = 0
theorem group_average_eq_zero ... (hρ : HasNoInvariantVector ρ) :
    (∑ g : G, ρ g) = 0
theorem trace_sum_eq_zero ... (hρ : HasNoInvariantVector ρ) :
    (∑ g : G, Matrix.trace (ρ g)) = 0
theorem trace_mul_residue_zero ... (hρ : HasNoInvariantVector ρ) (R : ℂ) :
    (∑ g : G, Matrix.trace (ρ g)) * R = 0
```

Proof route: `P *ᵥ v` is `G`-invariant since `ρ h * P = ∑ g, ρ (h * g) = P` by `Finset.mul_sum`, `map_mul`, and `Equiv.sum_comp (Equiv.mulLeft h)`; hence `P *ᵥ v = 0` by `hρ`. Testing on `Pi.single j 1` with `Matrix.mulVec_single_one` gives `P = 0`; applying `Matrix.trace` with `Matrix.trace_sum` and `Matrix.trace_zero` gives the trace sum, then multiply by `R`.

**Explicit `S₃` instantiation.** `s3Coeff (k : Fin 3)` gives coordinates of `x₀,x₁,x₂` in the basis `(e₀-e₂, e₁-e₂)` of the sum-zero subspace of `ℂ³` (`[1,0]`, `[0,1]`, `[-1,-1]`). `s3MatZ (p : Equiv.Perm (Fin 3)) : Matrix (Fin 2) (Fin 2) ℤ := Matrix.of fun i j => s3Coeff (p.symm i.castSucc) j`; `s3MatZ_one` and `s3MatZ_mul` are proved by `decide`; `s3MatC` casts by `Int.castRingHom ℂ` (`s3MatC_one`, `s3MatC_mul` via `Matrix.map_one`, `Matrix.map_mul`); `rhoS3 : Equiv.Perm (Fin 3) →* Matrix (Fin 2) (Fin 2) ℂ` is the resulting hom.

- `rhoS3_swap01 : rhoS3 (Equiv.swap 0 1) = !![0,1;1,0]`; `rhoS3_swap02 : rhoS3 (Equiv.swap 0 2) = !![-1,-1;0,1]`.
- `s3_noncommutative : Equiv.swap 0 1 * Equiv.swap 0 2 ≠ Equiv.swap 0 2 * Equiv.swap 0 1` (the group is genuinely non-abelian).
- `rhoS3_invariant_free : HasNoInvariantVector rhoS3`: for `v = (a,b)`, `swap 0 1` forces `b = a`, `swap 0 2` forces `-a-b = a`, so `3a = 0` in `ℂ`, hence `a = b = 0`.
- `s3_group_average_eq_zero`, `s3_trace_sum_zero`, `s3_trace_mul_residue_zero (R : ℂ)`.

Honest scope: finite-dimensional complex linear algebra only; `R` is an abstract common residue parameter and no analytic zeta/pole theorem is claimed.

## 3. `BerggrenZeta/QuaternionX014.lean`

Namespace `BerggrenZeta.QuaternionX014`; imports only `Mathlib`. Exact LLL-reduced integral forms from `experiments/output_round31_gkp_lossy.txt` (lines 284–320; raw Gram determinant `49/4 = 14²/16`):

```lean
def Q0 (x1 x2 x3 x4 : ℤ) : ℤ :=
  x1 ^ 2 + x2 ^ 2 + 5 * x3 ^ 2 + 5 * x4 ^ 2 - x1 * x2 + x1 * x3 - x1 * x4 + 4 * x3 * x4
def Q1 (x1 x2 x3 x4 : ℤ) : ℤ :=
  2 * x1 ^ 2 + 2 * x2 ^ 2 + 3 * x3 ^ 2 + 3 * x4 ^ 2 + 2 * x1 * x2 -
    2 * x1 * x3 - 2 * x1 * x4 - 2 * x2 * x3 + 3 * x3 * x4
```

Real versions `Q0R`, `Q1R` have the same formulas over `ℝ`. Exact completions proved by `ring`:

```lean
lemma twelve_mul_Q0 (x1 x2 x3 x4 : ℤ) :
    12 * Q0 x1 x2 x3 x4 =
      3 * (2 * x1 - x2 + x3 - x4) ^ 2 + (3 * x2 + x3 - x4) ^ 2 +
        14 * (2 * x3 + x4) ^ 2 + 42 * x4 ^ 2
lemma twelve_mul_Q1 (x1 x2 x3 x4 : ℤ) :
    12 * Q1 x1 x2 x3 x4 =
      6 * (2 * x1 + x2 - x3 - x4) ^ 2 + 2 * (3 * x2 - x3 + x4) ^ 2 +
        7 * (2 * x3 + x4) ^ 2 + 21 * x4 ^ 2
```

Consequences: `Q0_nonneg`, `Q1_nonneg`, `Q0R_nonneg`, `Q1R_nonneg`, `Q0_eq_zero_iff`, `Q1_eq_zero_iff`, `Q0R_pos`, `Q1R_pos`, `Q0_pos_of_ne_zero`, `Q1_pos_of_ne_zero`.

Schur-complement bounds: `seven_mul_x1_sq_le_twelve_mul_Q0 : 7 x1² ≤ 12 Q0` (from `60 Q0 - 35 x1² = (5x1-6x2+6x3-6x4)² + 6(2x2+3x3-3x4)² + 210(x3+x4)²`) and `seven_mul_x1_sq_le_six_mul_Q1 : 7 x1² ≤ 6 Q1` (from `60 Q1 - 70 x1² = 2(5x1+6x2-6x3-6x4)² + 3(4x2+x3+6x4)² + 105 x3²`). The lemmas `Q0_coord_bounds_of_le_four` and `Q1_coord_bounds_of_le_four` prove every integer representation of `n ≤ 4` has coordinates in `{-2,-1,0,1,2}`, so `repCount` over the 625-vector box is the full representation number.

| n | `repCount Q0 n` | `repCount Q1 n` | `thetaDiff n` | `normalizedDiff n = thetaDiff n / 6` | `f14Leading n` |
|---:|---:|---:|---:|---:|---:|
| 1 | 6 | 0 | 6 | 1 | 1 |
| 2 | 0 | 6 | -6 | -1 | -1 |
| 3 | 6 | 18 | -12 | -2 | -2 |
| 4 | 6 | 0 | 6 | 1 | 1 |

Declarations: `repCount_Q0_1..4` = `6,0,6,6`; `repCount_Q1_1..4` = `0,6,18,0`; `thetaDiff`, `thetaDiff_values : (6,-6,-12,6)`; `thetaDiff_eq_six_mul_f14Leading`; `normalizedDiff`, `normalizedDiff_values : (1,-1,-2,1)`; `normalizedDiff_eq_f14Leading`; `f14Leading = (1,-1,-2,1,0,...)`.

**Normalization / discrepancy note.** Round 31 proved `Θ(Q14_0) − Θ(Q14_1) = 6 f14`; the directive's tuple `(1,-1,-2,1)` is `(Θ(Q14_0) − Θ(Q14_1))/6`, not the raw difference. Lean records both the exact constant `6` (`thetaDiff`) and the normalized tuple `(1,-1,-2,1)` (`normalizedDiff`), matching `f14(τ) = η(τ)η(2τ)η(7τ)η(14τ) = q - q² - 2q³ + q⁴ + ...`. There is no mathematical discrepancy with Round 31; "normalized difference" in the directive means division by the parity-forced multiple `6`.

Formal common-Eisenstein / residue cancellation: `common_eisenstein_cancellation (E f : ℕ → ℂ) (n : ℕ) : (E n + 3 * f n) - (E n - 3 * f n) = 6 * f n`; `classChar2 : Fin 2 → ℂ` (`[1,-1]`); `classChar2_sum_zero : (∑ t : Fin 2, classChar2 t) = 0`; `classResidue (R : ℂ) := ∑ t : Fin 2, classChar2 t * R`; `classResidue_zero : classResidue R = 0`; `shared_pole_residue_cancellation : 1*R + (-1)*R = 0`.

Honest scope: only finite algebra and finite enumeration are formalized. The analytic Eisenstein decomposition `Θ(Q0) = E14 + 3 f14`, `Θ(Q1) = E14 - 3 f14`, the all-`n` theta identity, modularity, and the residue at `s = 1` are not formalized.

## 4. `BerggrenZeta/SymplecticHermiteLadder.lean`

Namespace `BerggrenZeta.SymplecticHermiteLadder`; imports only `Mathlib`.

Inequality chain (proved with `Real.sqrt_lt'`, `Real.lt_sqrt`, `Real.sqrt_eq_rpow`, `norm_num`): `one_lt_two_div_sqrt_three : 1 < 2/√3`, `two_div_sqrt_three_lt_sqrt_two : 2/√3 < √2`, `sqrt_two_lt_two : √2 < 2`, and `hermite_ladder_inequalities : 1 < 2/√3 ∧ 2/√3 < √2 ∧ √2 < 2 ∧ 2 < 4`.

```lean
def gramZ2 : Matrix (Fin 2) (Fin 2) ℤ := !![1, 0; 0, 1]
def gramA2 : Matrix (Fin 2) (Fin 2) ℤ := !![2, -1; -1, 2]
def gramD4 : Matrix (Fin 4) (Fin 4) ℤ :=
  !![2, -1, 0, 0; -1, 2, -1, -1; 0, -1, 2, 0; 0, -1, 0, 2]
def gramE8 : Matrix (Fin 8) (Fin 8) ℤ := -- E8 Cartan for Bourbaki simple roots (det 1)
theorem det_gramZ2 : gramZ2.det = 1 := by decide
theorem det_gramA2 : gramA2.det = 3 := by decide
theorem det_gramD4 : gramD4.det = 4 := by decide
```

Norm forms `normSq G v = v ⬝ᵥ (G *ᵥ v)` and certificates:

```lean
lemma normSq_Z2 (v : Fin 2 → ℤ) : normSq gramZ2 v = v 0 ^ 2 + v 1 ^ 2
lemma normSq_A2 (v : Fin 2 → ℤ) :
    normSq gramA2 v = v 0 ^ 2 + v 1 ^ 2 + (v 0 - v 1) ^ 2
lemma normSq_D4 (v : Fin 4 → ℤ) :
    normSq gramD4 v =
      2 * (v 0 ^ 2 + v 1 ^ 2 + v 2 ^ 2 + v 3 ^ 2 -
        v 0 * v 1 - v 1 * v 2 - v 1 * v 3)
lemma normSq_E8 (v : Fin 8 → ℤ) : -- 2 * (sum vᵢ² - v0v2 - v1v3 - v2v3 - v3v4 - v4v5 - v5v6 - v6v7)
lemma twelve_mul_normSq_D4 (v : Fin 4 → ℤ) :
    12 * normSq gramD4 v =
      6 * (2 * v 0 - v 1) ^ 2 + 2 * (3 * v 1 - 2 * v 2 - 2 * v 3) ^ 2 +
        4 * (2 * v 2 - v 3) ^ 2 + 12 * v 3 ^ 2
lemma four_mul_normSq_E8 (v : Fin 8 → ℤ) :
    4 * normSq gramE8 v = (v 0 + 2 * v 1 - 2 * v 2) ^ 2 +
      (-v 0 + 2 * v 1 + 2 * v 2 - 2 * v 3) ^ 2 + ... + (v 0) ^ 2
```

`four_mul_normSq_E8` is the squared norm of `2 ∑ vᵢ αᵢ` for the eight Bourbaki simple roots used in `Prove2meBridge/NewmathLinks.lean`; its zero locus forces `v = 0` (`normSq_E8_eq_zero_iff`), giving positive definiteness. `normSq_D4_eq_zero_iff` follows from the D₄ completion. Minimal norm certificates: `Z2_minNormSq : (∀ v, v ≠ 0 → 1 ≤ normSq gramZ2 v) ∧ normSq gramZ2 ![1,0] = 1`; `A2_minNormSq` (lower bound 2, witness `![1,0]`); `D4_minNormSq` (lower bound 2, witness `![1,0,0,0]`); `E8_minNormSq` (lower bound 2, witness `![1,0,0,0,0,0,0,0]`).

`LatticeData.hermite L = L.minNormSq / L.detGram^(1/L.rank)`, with `detGram = covolume²`, so `γ = minNormSq / covolume^(2/rank)`; `LatticeData.covolume L = Real.sqrt L.detGram`.

| lattice | data `(rank, detGram, minNormSq)` | `hermite` theorem | value | `covolume` theorem | value |
|---|---:|---|---:|---|---:|
| `Z²` | `(2, 1, 1)` | `z2_hermite` | `1` | `z2_covolume` | `1` |
| `A₂` | `(2, 3, 2)` | `a2_hermite` | `2 / Real.sqrt 3` | `a2_covolume` | `Real.sqrt 3` |
| `D₄` | `(4, 4, 2)` | `d4_hermite` | `Real.sqrt 2` | `d4_covolume` | `2` |
| `E₈` | `(8, 1, 2)` | `e8_hermite` | `2` | `e8_covolume` | `1` |
| `Λ₂₄` | `(24, 1, 4)` | `leech_hermite` | `4` | `leech_covolume` | `1` |

Bundled theorems: `hermite_ladder_values`, `hermite_ladder_strict`; data links `z2Data_detGram`, `a2Data_detGram`, `d4Data_detGram`; certification bundles `z2Data_certified`, `a2Data_certified`, `d4Data_certified`, `e8Data_certified`, `leechData_certified`.

Honest scope and corrections:
- `gramE8` determinant (`1`) is **not** evaluated by the Lean kernel: `by decide` on the 8×8 integer determinant exceeds recursion/heartbeat limits; it is encoded in `e8Data.detGram = 1` as the known unimodularity of `E₈`.
- The 24-dimensional Leech lattice is **not** constructed; `leechData` records the cited invariants `(rank 24, detGram 1, minNormSq 4)` and proves the resulting Hermite value `4`.
- The D₄/Hermite convention is `detGram = covolume²`, giving `γ(D₄) = 2 / 4^(1/4) = √2` (not `2 / 2^(1/4)`).
- Docstring links point to `BerggrenZeta/E8HarmonicDelta.lean` and to `Prove2meBridge/FractionalTorusHeatTraceShortest.lean` / `NewmathLinks.E8Lattice` in the separate `prove2me-bridge` project (not imported because the two projects have separate lakefiles).

## 5. Integration and hygiene

- `BerggrenZeta.lean` imports `BerggrenZeta.QuaternionX014` and `BerggrenZeta.SymplecticHermiteLadder` and has a Round 32 docstring section.
- `Prove2meBridge/NewmathLinks.lean` imports `Prove2meBridge.NonAbelianTraceCancellation` and adds `nonabelian_group_average_eq_zero`, `nonabelian_trace_sum_zero`, `nonabelian_trace_mul_residue_zero`, `s3_invariant_free`, `s3_group_average_eq_zero`, `s3_trace_sum_zero`, `s3_trace_mul_residue_zero`.
- Both `scripts/check_axioms.lean` files print axioms for all new main declarations (bridge: 93 declarations; berggren: 195 declarations).
- Both READMEs document the Round 32 modules; `ERRATA.md` section 13 records the normalization convention, finite scope, Hermite convention, and E₈/Leech encoding.
- Forbidden-token scan (`grep -nE "sorry|admit|native_decide|^axiom |[^a-zA-Z]axiom "` over the three new Lean files): **no matches**.

## 6. Build and axiom audit (exact commands, exit codes)

```bash
cd ~/newmath/lean/prove2me-bridge
lake build                                   # EXIT:0
# Build completed successfully (8730 jobs).
lake env lean scripts/check_axioms.lean      # EXIT:0
# 93 declarations; axioms only [propext, Classical.choice, Quot.sound] (or subset)

cd ~/newmath/lean/berggren-zeta
lake build                                   # EXIT:0
# Build completed successfully (8047 jobs).
lake env lean scripts/check_axioms.lean      # EXIT:0
# 195 declarations; axiom sets are {propext}, {propext, Quot.sound},
# or {propext, Classical.choice, Quot.sound}
```

Sample new axiom lines from the saved logs:

```text
'NonAbelianTraceCancellation.group_average_eq_zero' depends on axioms: [propext, Classical.choice, Quot.sound]
'NonAbelianTraceCancellation.s3_trace_mul_residue_zero' depends on axioms: [propext, Classical.choice, Quot.sound]
'BerggrenZeta.QuaternionX014.repCount_Q0_1' depends on axioms: [propext]
'BerggrenZeta.QuaternionX014.thetaDiff_values' depends on axioms: [propext]
'BerggrenZeta.QuaternionX014.normalizedDiff_values' depends on axioms: [propext, Classical.choice, Quot.sound]
'BerggrenZeta.SymplecticHermiteLadder.E8_minNormSq' depends on axioms: [propext, Classical.choice, Quot.sound]
'BerggrenZeta.SymplecticHermiteLadder.z2Data_certified' depends on axioms: [propext, Classical.choice, Quot.sound]
```

No `sorryAx` and no nonstandard axiom appears in either log. Build warnings are pre-existing project linter warnings (`Definitions/*.lean`, `FiniteProduct.lean`, `NewmathLinks.lean:85`); the new modules themselves produce no warnings.

## 7. Honest limitations

- `NonAbelianTraceCancellation` proves only the finite-dimensional linear-algebra statement; it does not identify the abstract residue `R`, prove zeta continuation, or construct an analytic representation-theoretic zeta factor.
- `QuaternionX014` proves only `n = 1..4` representation counts and the exact constant `6`; it does not prove `Θ(Q0) − Θ(Q1) = 6 f14` for all `n`, nor the analytic Eisenstein decomposition. The directive's `(1,-1,-2,1)` is `(Θ0−Θ1)/6`, not `Θ0−Θ1`.
- `SymplecticHermiteLadder` proves the exact real chain, `Z²/A₂/D₄` Gram determinants, and `Z²/A₂/D₄/E₈` minimal norm-squared facts; the E₈ determinant and Leech invariants are encoded cited data, and the cross-project E₈/heat-trace links are docstring-level only.
