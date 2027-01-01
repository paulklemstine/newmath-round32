# newmath — Round 32 snapshot (under 100 MB)

This repository is a standalone, <100 MB importable snapshot of **Round 32** of the
`newmath` research program.

- Source repository: https://github.com/paulklemstine/newmath
- Source commit packaged: `8ccbed751eb0d645162b444098978e318198afc8`
- Branch in this repository: `round32`
- Zip archive: https://github.com/paulklemstine/newmath-round32/archive/refs/heads/round32.zip

## Contents

- `round32/` — Round 32 directive (`directive.md`), synthesis (`SUMMARY.md`), baseline audit,
  Track 1 phase-Weyl/BGS report, Track 2 Lean report, Track 3 GKP+Steane / genus-2 Siegel
  report, Track 4 high-k scattering report, and Lean build/axiom logs.
- `experiments/` — all Round-32 scripts, outputs, and JSON atlases:
  - `pythagorean_zeta_round32_phase_weyl.py` / `output_round32_phase_weyl.txt` /
    `round32_phase_weyl.json`
  - `pythagorean_zeta_round32_gkp_siegel.py` / `output_round32_gkp_siegel.txt`
  - `round32_semiclassical_scattering.py` / `output_round32_semiclassical_scattering.txt` /
    `round32_semiclassical_poles.json`
  - `round32_baseline_audit.py` / `output_round32_baseline_audit.txt`
  - `round32_audit.py` / `output_round32_audit.txt` (**71/71 PASS**)
- `lean/berggren-zeta/` — full Lean source including `QuaternionX014.lean` and
  `SymplecticHermiteLadder.lean`.
- `lean/prove2me-bridge/` — full Lean source including `NonAbelianTraceCancellation.lean`
  and updated `NewmathLinks.lean`.
- `ERRATA.md` (§15), `paper/round32-addendum.md`, and the updated repository `README.md`.
- Lean build artifacts (`.lake/`) are omitted; build with Mathlib available using each
  project's `lakefile.toml`.

## Verification summary

- `experiments/round32_audit.py`: **71/71 PASS**
- `lean/berggren-zeta`: `lake build` exit 0 (8047 jobs); `scripts/check_axioms.lean` exit 0,
  standard axioms only.
- `lean/prove2me-bridge`: `lake build` exit 0 (8730 jobs); `scripts/check_axioms.lean` exit 0,
  standard axioms only.
