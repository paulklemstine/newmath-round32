# Round 32 — Track 1: Parabolic vs cusp-free convex-cocompact fractal Weyl law & BGS phase diagram

**Date:** 2026-12-31. **Task:** Round 32 Track 1 (H1A, H1B).
**Script:** `../experiments/pythagorean_zeta_round32_phase_weyl.py`.
**Output:** `../experiments/output_round32_phase_weyl.txt` (exit 0, total runtime `200.8 s`).
**Machine-readable atlas:** `../experiments/round32_phase_weyl.json`.
**Files read first:** `round32/directive.md` (Track 1, Part I), `round31/weyl-bgs.md`,
`experiments/pythagorean_zeta_round31_weyl_bgs.py`, `experiments/output_round31_weyl_bgs.txt`,
`experiments/round31_weyl_resonances.json`, `round30/track3-weyl-bgs.md`, `round29/track2-complex-ruelle.md`,
`experiments/pythagorean_zeta_round29_complex_ruelle.py`, `round26/frontier3-ruelle.md`, `round25/transfer-subtree-audit.md`.
**Read-only check:** `/home/raver1975/lean` and `/home/raver1975/newmath/lean` were not modified; the
script writes only `round32_phase_weyl.json` and stdout under `~/newmath/experiments`.

## 0. Verdict box

1. **Definitions/cusp check (H1A).** `W_AC={A,C}*` has two parabolic cusps (A fixes `u=1`, C fixes
   `u=0`). `W_AB={A,B}*` has one parabolic cusp (`u=1`) and orientation-reversing hyperbolic B
   (`det=-1`, fixed `u=√2−1=0.414213562373`, `|F_B'(√2−1)|=0.171572875254`). `W_no_run` is the
   subshift over `{A,C}` forbidding `A^3` and `C^3` (runs ≤2), induced on blocks `C^m A^n`,
   `m,n∈{1,2}`: a 4-state Markov shift with 4 block branches and **zero parabolic cusps in its limit
   set**. `Λ_no_run ⊂ [6/11,5/7]=[0.545454545,0.714285714]`, so neither fixed point 0 nor 1 lies in
   `Λ_no_run`; on `[1/2,1]` every block has `max|F'|=4/49=0.081632653`. **Caveat:** the ambient group
   `<A,C>=Γ_θ` is still the non-uniform lattice with two cusps — “zero parabolic cusps” is true for
   the subshift limit set, not the group.
2. **Hausdorff dimensions** (leading zero of `det(I−L_{s,1})=0`; N=32/48/64 agree to ≤3.3e−16):
   `δ_AC=0.828950928653832` (N=32 `0.828950928653832`, N=48 `0.828950928653831`, N=64
   `0.828950928653832`), `δ_AB=0.719498024836644` (all N), and new
   `δ_no_run=0.398073004662983` (all N). The directive's `δ_AC≈0.703` is stale/false. Independent
   word-sum check for `W_no_run` at `s=δ_no_run`: `S_8=1.569684`, `S_10=1.569032`,
   `S_12=1.568957`, `S_14=1.569002` (constant ⇒ pressure zero).
3. **s=1 convergence / residue.** All three have `δ(W)<1`, so height series converge at `s=1` and
   there is no pole at `s=1`: `ρ_L(1)=0.352652281467` (`W_AC`), `0.337322512485` (`W_AB`),
   `0.139846571820` (`W_no_run`). For `W_no_run` the induced operator is a finite sum of analytic
   weights `D_{n,m}^{−2s}`, so its determinant is entire in `s`; `ρ_L(1/2)=0.709283368011` is finite
   (no `s=1/2` pole). Only the full ternary `{A,B,C}*` has the `s=1` pole (residue `1/(2π)`, Round 26).
4. **H1A results (T≤100, N∈{32,48,64}, |s48−s64|<1e−6).**
   - `W_AC` (Round-31 baseline reused; 149 inside, 51 raw accepted, **50 unique** after merging one
     duplicate pair at `Im=41.849864644`, 90 stability failures, 8 residual failures): max accepted
     `Im=49.885093`; unique fits `[10,100]` `β=0.982613±0.038893` (95% CI `[0.905334,1.059891]`,
     R²=0.87763), complete stabilized range `[10,49]` `β=1.490546±0.022501` (CI
     `[1.444995,1.536096]`, R²=0.99141).
   - `W_AB`: 114 inside, 99 raw accepted, **94 unique** accepted, **15 stability failures** (all
     `Im∈[87.655046,99.818317]`), 0 residual failures; max accepted `Im=88.964051377`. Primary
     σ0=0.25, `[10,100]`: `β=1.742969±0.019405`, CI `[1.704412,1.781526]`, `C=0.0395166`,
     R²=0.98909, `z(β−δ_AB)=52.74`, `z(β−1)=38.29`. Complete stabilized `[10,88]`:
     `β=1.800176±0.017847`, CI `[1.764638,1.835713]`, R²=0.99249; σ0=0.35 `[10,100]`:
     `β=1.469155±0.018270`, CI `[1.432853,1.505457]`, R²=0.98642.
   - `W_no_run`: 19 inside, 17 raw = **17 unique** accepted, **2 stability failures**
     (`Im=69.257095, 76.371787`), 0 residual failures; max accepted `Im=64.132460977`; max accepted
     `|s48−s64|=4.331e−8`. Primary σ0=0.25, `[10,100]`: `β=0.825752±0.019040`, CI
     `[0.787920,0.863584]`, `C=0.450295`, R²=0.95482, `z(β−δ_no_run)=22.46`, `z(β−1)=−9.15`.
     Complete stabilized `[10,64]`: `β=0.874176±0.028754`, CI `[0.816503,0.931850]`, R²=0.94577.
     σ0=0.30 `[10,100]`: `β=0.553545±0.021099`, CI `[0.511622,0.595469]`, R²=0.88550; σ0=0.35
     (4 roots) `[10,100]`: `β=0.323702±0.016293`, CI `[0.291328,0.356076]`, R²=0.81601.
5. **H1A falsification outcome.** The hypothesis that removing parabolic cusps shifts `β` cleanly onto
   `δ(W_no_run)=0.398073` is **falsified** at every tested σ0: σ0=0.25 gives `β≈0.83–0.87`, rejecting
   `β=δ_no_run` (z=22.5 for `[10,100]`, z=16.6 for `[10,64]`) and `β=1` (z=−9.15, −4.38). `W_AB`
   rejects both `δ_AB=0.719498` and 1 even more strongly. `W_AC`'s complete stabilized range rejects
   `δ_AC=0.828951` and 1. No system supports `β=δ(W)` with these N≤64 data; removing cusps does not
   cure the mismatch.
6. **H1B results (W_no_run twisted gaps, p=5,7,11,13,17).** All five winners are accepted at
   N=32/48/64 with `|s48−s64|≤1.25e−16` and residual `≤1.3e−13`:
   - p=5: `Δ=0.126680966` (k=3 principal, dim 6, `σ1=0.271392039+0.891393781i`) vs `W_AC Δ=0.202106887`.
   - p=7: `Δ=0.099447425` (k=6 cuspidal, dim 6, `σ1=0.298625580+1.172761110i`) vs `W_AC Δ=0.234314870`.
   - p=11: `Δ=0.073074301` (k=12 split-principal, dim 6, `σ1=0.324998704+1.294375407i`) vs `W_AC Δ=0.235746694`.
   - p=13: `Δ=0.082270579` (k=2 cuspidal, dim 12, `σ1=0.315802425+1.039741585i`) vs `W_AC Δ=0.223647665`.
   - p=17: `Δ=0.113342675` (k=18 small, dim 8, `σ1=0.284730330+2.456066231i`) vs `W_AC Δ=0.236423899`.
   Removing cusps **does not widen** the absolute BGS gap: `Δ` shrinks from `[0.2021,0.2357]` to
   `[0.0731,0.1267]`, roughly with `δ_no_run/δ_AC=0.4802` (`Δ/δ` is 0.184–0.318 vs 0.244–0.285 for
   `W_AC`). Non-principal irreps dominate `W_no_run` at p=7,11,13,17 (at p=5 principal wins).
7. **All raw candidates (including duplicates and failures) are in `round32_phase_weyl.json`; fits use
   accepted unique roots only.**

## 1. Exact definitions, operators, and checks

**Generators.** `M_A=[[2,-1],[1,0]]`, `M_B=[[2,1],[1,0]]`, `M_C=[[1,2],[0,1]]`,
`F_M(u)=(c+du)/(a+bu)`: `F_A(u)=1/(2−u)`, `F_B(u)=1/(2+u)`, `F_C(u)=u/(1+2u)`; derivatives
`|F_A'|=1/(2−u)²`, `|F_B'|=1/(2+u)²`, `|F_C'|=1/(1+2u)²`. On `[0,1]`,
`A([0,1])=[1/2,1]`, `B([0,1])=[1/3,1/2]`, `C([0,1])=[0,1/3]`.

**Block formulas.** For `C^m A^n`, `m,n≥1`: `A_m=1+u(2m−1)`, `B_m=1+2mu`, `R_m=B_m/A_m`,
`D_{n,m}=nA_m+B_m`, `|F_{A^n C^m}'(u)|=D_{n,m}^{−2}`, `1−F_{A^n C^m}(u)=1/(n+R_m)`.
- `W_AC`/`W_no_run`: `(L_{s,ρ}f)=Σ_{m,n} D_{n,m}^{−2s} ρ(A^n C^m)^T f(F_{A^n C^m}(u))` with
  `(m,n)∈ℕ²` for `W_AC`, and `(m,n)∈{1,2}²` for `W_no_run` (same transpose convention as Round 29).
- `W_AB`: blocks `B A^n`, `n≥0`, `R=(2+u)/(1+u)`,
  `(L_{s,ρ}f)(u)=(1+u)^{−2s} Σ_{n≥0} (n+R)^{−2s} ρ(A^n B)^T f(1−1/(n+R))`; direct sum for
  `n<ntail` (`ntail=60` discovery, `400` refinement) + exact Hurwitz tail grouped mod p; `s=1/2` is
  the Hurwitz pole.

**`W_no_run` SFT.** States `(A1,A2,C1,C2)`; transitions `A1→A2(A), A1→C1(C), A2→C1(C),
C1→C2(C), C1→A1(A), C2→A1(A)`. Allowed word counts length 1..10:
`2,4,6,10,16,26,42,68,110,178` (growth `φ=(1+√5)/2=1.618033989`). Block images of `[1/2,1]` are
disjoint: `(1,1)→[4/7,3/5]`, `(1,2)→[7/10,5/7]`, `(2,1)→[6/11,5/9]`, `(2,2)→[11/16,9/13]`;
their union is contained in `[6/11,5/7]`.

**H1A numerical protocol.** Discovery at `N=16` of local minima of `min|1−λ(O(s))|` (threshold 0.5);
Newton refinement at N=16; independent refinement from the same N=16 seed at N=32,48,64
(Chebyshev-Lobatto collocation on `y=1−u∈[0,1/2]` for `W_no_run`, `y∈[0,2/3]` for `W_AB`).
Acceptance: `σ0=0.25≤Re≤δ(W)`, `0≤Im≤100`, residual `|λ−1|≤1e−6` at all three N, and
`|s48−s64|<1e−6`. Discovery grids: `W_AB` N=16 `Re∈[0.20,0.72]` step 0.005, `Im∈[0,100]` step
0.125 (84,105 points); `W_no_run` N=16 `Re∈[0.20,0.40]` step 0.0025, `Im∈[0,100]` step 0.0625
(129,681 points). `W_AC` reuses Round-31 JSON (validated by recomputing `δ_AC` at N=32/48/64 above).

## 2. H1A — candidate accounting and Weyl fits

### 2.1 Candidate / stability accounting

| System | δ(W) | parabolic cusps | inside | accepted raw | accepted unique | stability failures | residual failures | max accepted Im |
|:---|:---:|:---:|---:|---:|---:|---:|---:|---:|
| W_AC | 0.828950928653832 | 2 | 149 | 51 | 50 | 90 | 8 | 49.885093293 |
| W_AB | 0.719498024836644 | 1 | 114 | 99 | 94 | 15 | 0 | 88.964051377 |
| W_no_run | 0.398073004662983 | 0 (SFT limit set) | 19 | 17 | 17 | 2 | 0 | 64.132460977 |

Stability failures have `Im>50` for `W_AC` (smallest `51.033547`), start at `Im=87.655046` for
`W_AB`, and are at `Im=69.257095, 76.371787` for `W_no_run`; they are excluded from every fit.
`W_AC` raw 51 accepted contain one duplicate pair (agreeing to 4e−13 at `0.282715557+41.849864644i`,
unique 50). `W_AB` raw 99 accepted contain 5 duplicate pairs (same N64 root to <1e−11, unique 94).

### 2.2 Cumulative counts at σ0=0.25 (unique accepted roots)

```
T:          10    20    30    40    50    60    70    80    90   100
W_AC:       4    14    25    37    50    50    50    50    50    50
W_AB:       2     7    16    27    42    53    66    83    94    94
W_no_run:  3     6     7     8    12    16    17    17    17    17
```
The `W_AC` plateau after `T≈50` and `W_no_run` plateau after `T≈64` are stability/exclusion effects;
`W_AB` keeps finding accepted roots up to `Im≈89`.

### 2.3 Weyl fits (OLS of `log N(T)=log C+β log T`; 95% CI from t_{n−2})

| System | σ0 | T range | β | SE | 95% CI | C | R² | z(β−δ) | z(β−1) |
|:---|:---:|:---:|---:|---:|:---:|---:|---:|---:|---:|
| W_AC unique | 0.25 | 10–100 | 0.982613 | 0.038893 | [0.905334,1.059891] | 0.762081 | 0.87763 | 3.95 | −0.45 |
| W_AC unique | 0.25 | 10–49 | 1.490546 | 0.022501 | [1.444995,1.536096] | 0.150309 | 0.99141 | 29.40 | 21.80 |
| W_AC (Round31 raw) | 0.25 | 10–100 | 0.996028 | 0.039009 | [0.918518,1.073538] | 0.733223 | 0.87988 | 4.28 | −0.10 |
| W_AC (Round31 raw) | 0.25 | 10–49 | 1.502629 | 0.021650 | [1.458801,1.546458] | 0.145114 | 0.99217 | 31.11 | 23.21 |
| W_AB | 0.25 | 10–100 | 1.742969 | 0.019405 | [1.704412,1.781526] | 0.0395166 | 0.98909 | 52.74 | 38.29 |
| W_AB | 0.25 | 10–88 | 1.800176 | 0.017847 | [1.764638,1.835713] | 0.0326319 | 0.99249 | 60.55 | 44.84 |
| W_AB | 0.35 | 10–100 | 1.469155 | 0.018270 | [1.432853,1.505457] | 0.0445988 | 0.98642 | 41.03 | 25.68 |
| W_no_run | 0.25 | 10–100 | 0.825752 | 0.019040 | [0.787920,0.863584] | 0.450295 | 0.95482 | 22.46 | −9.15 |
| W_no_run | 0.25 | 10–64 | 0.874176 | 0.028754 | [0.816503,0.931850] | 0.381677 | 0.94577 | 16.56 | −4.38 |
| W_no_run | 0.30 | 10–100 | 0.553545 | 0.021099 | [0.511622,0.595469] | 0.779070 | 0.88550 | 7.37 | −21.16 |
| W_no_run | 0.35 | 10–100 | 0.323702 | 0.016293 | [0.291328,0.356076] | 0.922674 | 0.81601 | −4.56 | −41.51 |

Additional JSON fits: `W_AB` σ0=0.25 `[20,100]` `β=1.632270±0.018604`; σ0=0.35 `[20,100]`
`β=1.468791±0.023900`; `W_no_run` σ0=0.25 `[20,100]` `β=0.836219±0.027689`; σ0=0.30 `[10,64]`
`β=0.556436±0.038490`; σ0=0.35 `[10,64]` `β=0.242360±0.026261`. Sensitivity to σ0 and range is
large, as in Round 31.

**β vs δ(W) (primary σ0=0.25).** `W_AC` raw `[10,100]` `β=0.996028±0.039009` (includes the post-50
plateau) is not evidence for `β=δ_AC`; on the complete stabilized range `[10,49]`
`β=1.502629±0.021650`, rejecting both `δ_AC=0.828951` and 1. `W_AB` `β=1.742969±0.019405` differs
from `δ_AB=0.719498` by z=52.7 and from 1 by z=38.3. `W_no_run` `β=0.825752±0.019040` differs from
`δ_no_run=0.398073` by z=22.5 and from 1 by z=−9.15 (stabilized `[10,64]` gives
`β=0.874176±0.028754`, same rejection). Removing both parabolic cusps does **not** move `β` onto the
smaller Hausdorff dimension.

## 3. H1B — twisted Ruelle / BGS gaps for W_no_run

For each p, the twisted operator is `L_{s,ρ}` on `W_no_run` (four blocks), using all nontrivial
irreps of `SL2(Fp)` (`p+3` irreps for p=5,7,11,13; 20 for p=17 via `r29.all_irreps(17)`). All rep
matrices pass unitarity (`≤2.1e−15`) and `A^p=C^p=I` (`≤1.0e−14`). Discovery: N=4,
`Re∈[0.00,0.40]` step 0.02, `Im∈[0,3]` step 0.05 plus extended `Im∈[3,10]` step 0.1; Newton at N=8;
top 5 distinct roots per p (plus best principal-family root) refined at N=32,48,64 with shift-invert
Arnoldi (k=16).

### 3.1 Winners (N=32/48/64)

| p | W_no_run winner (k, family, dim) | σ1(W_no_run) | Δ_p(W_no_run) | \|s48−s64\| | W_AC principal winner | σ1(W_AC) | Δ_p(W_AC) | ratio Δ_no/Δ_AC |
|:---:|:---|:---:|---:|---:|:---|:---:|---:|---:|
| 5 | k=3, principal, 6 | 0.271392039+0.891393781i | 0.126680966 | 1.24e−16 | principal, 6 | 0.626844041+0.071497204i | 0.202106887 | 0.626802 |
| 7 | k=6, cuspidal, 6 | 0.298625580+1.172761110i | 0.099447425 | 5.55e−17 | principal, 8 | 0.594636058+0.000000000i | 0.234314870 | 0.424418 |
| 11 | k=12, split-principal, 6 | 0.324998704+1.294375407i | 0.073074301 | 5.55e−17 | principal, 12 | 0.593204235+0.024955721i | 0.235746694 | 0.309970 |
| 13 | k=2, cuspidal, 12 | 0.315802425+1.039741585i | 0.082270579 | 5.55e−17 | principal, 14 | 0.605303264+0.040592763i | 0.223647665 | 0.367858 |
| 17 | k=18, small, 8 | 0.284730330+2.456066231i | 0.113342675 | 1.11e−16 | principal, 18 | 0.592527030+0.037101999i | 0.236423899 | 0.479404 |

Principal-family best for `W_no_run`: p=5 `0.271392039+0.891393781i` (`Δ=0.126680966`); p=7
`0.264539447+4.741033576i` (`Δ=0.133533557`); p=11 `0.312903597+0.495948453i` (`Δ=0.085169408`);
p=13 `0.296772729+0i` (`Δ=0.101300275`); p=17 `0.263329439+0.877312935i` (`Δ=0.134743565`). Thus
**non-principal irreps give the worst (rightmost) W_no_run zero for p=7,11,13,17**; principal wins
at p=5.

### 3.2 Interpretation and falsification of the “gap-widening” expectation

- Absolute gaps shrink: `Δ(W_no_run)∈[0.073074301,0.126680966]` vs
  `Δ(W_AC)∈[0.202106887,0.236423899]`. Normalized, `Δ/δ` is `0.183570–0.318236` for `W_no_run` vs
  `0.243810–0.285209` for `W_AC` (p=7 and p=11 are smaller than every W_AC relative gap).
- Removing parabolic cusps does **not** widen or stabilize the BGS gap; it remains positive in the
  tested box but at roughly half the absolute size, near `δ_no_run/δ_AC=0.4802` (p=5 is larger,
  relative 0.318 vs 0.244, so no simple universal proportionality).
- **Box/completeness caveat:** `σ1` claims are over the scanned box `Re∈[0,0.40]`, `0≤Im≤10`, with
  N=4 discovery and stated tolerances. The extended `Im∈[3,10]` scan confirmed no zero with larger Re
  up to Im=10 (it also verified the p=17 winner at `Im=2.456`). No claim is made outside the box, and
  no theorem `inf_p Δ_p>0` is proved.

## 4. Proved / numerical / interpretive ledger

**Proved / exact algebra (independent of numerics).**
- Möbius matrices and fixed points: A parabolic at u=1, C parabolic at u=0, B orientation-reversing
  hyperbolic det −1 fixing `√2−1`; branch images on `[0,1]` are `[1/2,1],[1/3,1/2],[0,1/3]`.
- `W_no_run` block images are exact rational intervals `[4/7,3/5]`, `[7/10,5/7]`, `[6/11,5/9]`,
  `[11/16,9/13]`; hence `Λ_no_run⊂[6/11,5/7]` and no parabolic fixed point is in the SFT limit set;
  max derivative on `[1/2,1]` is `4/49`. The SFT adjacency graph and word counts are exact.
- Exact block identities `A_m=1+u(2m−1)`, `B_m=1+2mu`, `D_{n,m}=A_m(n+R_m)`,
  `1−F_{A^nC^m}=1/(n+R_m)` (Round 25/26, reused).
- `ρ_L(1)<1` for all three ⇒ height series converge at s=1, no s=1 pole; the `W_no_run` operator is a
  finite sum of analytic weights with no s=1/2 pole. `det(I−L_{s,ρ})` is a finite-rank analytic
  family for `W_no_run`; the twist is `ρ(A^n C^m)^T` (same as Round 29). Rep matrices are unitary
  and satisfy `A^p=C^p=I`.

**Numerical / computer-assisted (finite N, grid, box).**
- `δ_AC=0.828950928653832`, `δ_AB=0.719498024836644`, `δ_no_run=0.398073004662983` (N=32/48/64 agree
  to ≤3.3e−16; independent word-sum check for `δ_no_run`).
- H1A: 50/94/17 unique accepted roots for W_AC/W_AB/W_no_run; all counts, fits, CIs, R², z-scores in
  §2. Stability failures: AC 90 inside (+8 residual failures), AB 15 inside, no_run 2 inside.
- H1B: all five winner values in §3.1 accepted at N=32/48/64 with `|s48−s64|≤1.25e−16` and residual
  ≤1.3e−13. Runtime total `200.8 s` on 8 workers (BLAS threads 1); BGS per-p times 3.9 s (p=5),
  8.9 s (p=7), 23.2 s (p=11), 50.1 s (p=13), 41.3 s (p=17).

**Failed / not established.**
- **H1A fractal Weyl law (`β=δ(W)`) is not supported for any of the three systems**: W_AC
  stable-range `β=1.490546±0.022501` vs `δ_AC=0.828951`; W_AB `β=1.742969±0.019405` vs
  `δ_AB=0.719498`; W_no_run `β=0.825752±0.019040` vs `δ_no_run=0.398073` (primary σ0=0.25).
  The proposed cusp-removal mechanism to move `β` onto `δ(W_no_run)` is falsified.
- **Parabolic enhancement `β=1`** is also rejected for W_AB and W_no_run (and W_AC's complete stabilized range); only the plateau-contaminated W_AC `[10,100]` raw fit is compatible with 1.
- **BGS gap widening by removing cusps is falsified**: absolute `Δ_p` is smaller than W_AC at every p=5,7,11,13,17; the observed W_no_run floor is `0.073074301` (p=11).
- Uniform `inf_p Δ_p>0` is not proved; only finite p and the stated Im box are checked.
- High-Im N=48/64 stability fails for a significant fraction of candidates (AC 90/149; AB 15/114; no_run 2/19), so all T=100 count fits remain limited by the accepted window.

## 5. Reproduce

```
cd ~/newmath/experiments
python3 pythagorean_zeta_round32_phase_weyl.py > output_round32_phase_weyl.txt
```

The script reads `pythagorean_zeta_round29_complex_ruelle.py`, `round31_weyl_resonances.json`, and `round29_resonance_table.json` from `~/newmath/experiments`, writes only `round32_phase_weyl.json` and stdout, and does not touch either Lean tree.
