# Matsaev's conjecture fails for p = 3 and for every p in [11/5, 41/10]

Matsaev's conjecture (popularised by Peller) states that for 1 < p < ∞, every contraction T of an
L^p space and every polynomial P satisfy ‖P(T)‖ ≤ ‖P(S)‖, where S is the right shift on ℓ^p(Z₊).
For p = 2 this is von Neumann's inequality; the only counterexample known to us is Drury's for p = 4 (LAA 2011).

This repository proves:

* **Theorem 1 (p = 3, exact rational arithmetic).** For
  `T = [[49431/200000, 860779/1000000], [-974127/1000000, 14251/125000]]` and `P(z) = 1 - (5/2) z - (5/2) z²`,
  T is a contraction of ℓ³₂ and ‖P(T)‖₃³ ≥ 113.819 > 112 ≥ ‖P(S)‖₃³. By duality the conjecture also fails for p = 3/2.
* **Theorem 2 (continuum).** The conjecture fails for every p in [11/5, 41/10], and so for every p in [41/31, 11/6]:
  nine explicit rational pairs (T, P) with certificates in `certs/interval_*.json`; the claimed range is
  `certs/claim.json` and its coverage is checked mechanically. Nothing is claimed above p = 41/10. Since 4 ∈ [19/5, 41/10] this also re-proves Drury's case.

The upper bound for the shift comes from a **certificate principle**: if
|a₀x + a₁y + a₂z|^p ≤ K|x|^p + Φ(x,y) − Φ(y,z) on R³ with Φ(0,0) = 0, then telescoping gives ‖P(S)‖_p^p ≤ K.
Potentials are found by linear programming and the pointwise inequality is checked by branch and bound
(exact rationals for p = 3, Arb ball arithmetic otherwise). Continuity in p uses Riesz-Thorin log convexity.

## Verification layers

| layer | command | expected |
|:-|:-|:-|
| (a) exact rational proof, p = 3 | `python verify/verify_zero_float.py` | `ALL_PASS` (354242 boxes) |
| (a) AST audit | `python verify/ast_audit.py verify/verify_zero_float.py` | `(0, 0, 0)` |
| (a) Arb replay of the intervals | `cd verify && python verify_intervals_arb.py` (or `STEM PART` per shard) | `ARB_ALL_PASS` |
| (b) 50 digit audit | `python verify/hp_check.py` | `HP_ALL_PASS` |
| (c) tests with negative controls | `python -m pytest -W error tests` | all pass |
| (d) Lean 4.36.0, core only | `cd lean && lean -DwarningAsError=true Matsaev.lean` | axioms ⊆ {propext, Quot.sound} |
| (e) tables | `python scripts/make_table.py` | regenerates `paper/intervals_*.tex` |
| (e) paper | `paper/main.pdf` | 0 warnings |

Requirements: Python 3.12, `numpy scipy mpmath python-flint pytest`; Lean 4.36.0.

License: MIT.
