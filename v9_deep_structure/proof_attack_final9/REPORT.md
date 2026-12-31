# `proof_attack_final9`: Targeted Counterexample Hunt & Exact `χ_j(t)·χ_k(t)` Factorization Law

**Workspace:** `v9_deep_structure/proof_attack_final9/`
**Python:** `c:\github\paper\knotai-slice-genus-gap\.venv\Scripts\python.exe`

---

## Summary

We searched directly for a counterexample to `(t+1)^4 | D_δ(t)` (and to fixed-sign `Q_δ(t)`) by pairing high-rank non-algebraic / asymmetric tangles (`T_16n197566`, `T_a`, `T_b`, `T_CKMC`, braid/pretzel sums) against small real probes (`P(2,-3)`, `P(2,-5)`, `P(3,-5)`, `P(2,-7)`, `P(3,-4)`, `P(3,-7)`, `P(4,-5)`, `B3a`, `B3b`, `B4b` + `rot90`/twists), keeping simplified closures `≤ 28c`.

1. **Counterexamples found (`01`–`02`):** **`0`**. Across **`42/42`** `D ≠ 0` hits (**`146/146`** active `δ`-slices): `mult(t+1) = 4` on `42/42` (slices: `114` at `4`, `32` at `6`, `0` `< 4`), `Q_fixed = True` and `all_slices_fixed = True` on `42/42`, `delta_bad = 0` on `42/42`.
2. **New exact two-parameter factorization law discovered (`03`–`05`, VERIFIED `24/24`, not yet proven for all `j, k`):**
   For every tested `V`-matching tangle `T` (both non-algebraic and algebraic/braid sums) and `(j, k) ∈ {1, 2} × {1, 2, 3}`:
   $$D_{\delta + (j - k)}\!\big(T \mid P(2j+1, -(2k+1))\big) \;=\; D_{\delta}\!\big(T \mid P(3, -3)\big) \cdot \chi_j(t)\,\chi_k(t)$$
   equivalently $Q_{\delta + (j - k)}(T \mid P(2j+1, -(2k+1))) = Q_{\delta}^{(0)}(T) \cdot \chi_j(t)\,\chi_k(t)$, where $\chi_n(t) = \sum_{r=0}^{n-1} t^{2r - (n-1)}$.
   - In particular, the minimal `17`-crossing pair `T_a | P(3,-3)` satisfies `Q_δ(t) = 1` on both active `δ`-slices (`δ ∈ {0, 1}`):
     $$D_\delta(t) = t^{-3} + 2t^{-2} - t^{-1} - 4 - t + 2t^2 + t^3 = (t - 1)^2 (t + 1)^4 / t^3.$$

---

## Scripts & Verified Results

| Script | Exit | Runtime | Outcome |
| --- | ---: | ---: | --- |
| `01_hunt_p2m3_vs_high_rank.py` | `0` | `120.4s` | `18/18` `D ≠ 0` hits (`72/72` slices: `54` at `4`, `18` at `6`), `Q_fixed = True/True` (`18/18`), `dbad = 0`, `0` anomalies. Only 2 distinct `Q(t)` (`[2,4,8,8,8,4,2]` and `[2,2,4,6,8,6,4,2,2]`, both `Q(1) = 36`). Budget stopped before reaching `P(2,-5)+`. Saved `hunt_p2m3_results.json`. |
| `02_hunt_pass2_fresh_families.py` | `0` | `100.6s` | Completed all `14 × 18` fresh pairs (`0` `too_big`): `24/24` `D ≠ 0` hits (`74/74` slices: `60` at `4`, `14` at `6`), `Q_fixed = True/True` (`24/24`), `dbad = 0`, `0` anomalies across all 4 regimes (`HxV: 8, VxH: 12, HxD: 2, VxD: 2`). Saved `hunt_pass2_results.json`. |
| `03_dissect_ta_p3m5.py` | `0` | `14s` | `T_a | P(3, -(2k+1))` for `q = 1, 3, 5, 7, 9`: `q=1` gives `D=0`; `q=3,5,7,9` (`k=1..4`) give exact `Q_δ(t) = χ_k(t)` on both active slices, with `derivs at -1 = [0, 0, 0, 0]`. |
| `04_dissect_ta_grid.py` | `0` | `5.8s` | `T_a | P(p, -q)` for `p ∈ {2..5}, q ∈ {2..7}`: `6/6` `D ≠ 0` hits (`(j,k) ∈ {1,2}×{1,2,3}`), all giving exact `Q_δ(t) = χ_j(t)·χ_k(t)`. |
| `05_test_chi_jk_law.py` | `0` | `8.6s` | Tested the universal `χ_j(t)·χ_k(t)` law + `δ + (j - k)` shift across `4` distinct `V`-matching tangles (`T_a`, `rot90(T_16n197566)`, `vsum(P2m3,P2m5)`, `vsum(B4b,P2m5)`): **`24/24 PASS`** (`0` failures). |

### Base `Q_δ^{(0)}(T)` at `(j, k) = (1, 1)` (`T | P(3, -3)`)

| Tangle `T` | `simp_c` | Active `δ₀` | `Q_δ^{(0)}(T)` | `(j, k)` checks |
| --- | ---: | --- | --- | --- |
| `T_a` | `17` | `[0, 1]` | `[[1], [1]]` | `6/6 PASS` |
| `rot90(T_16n197566)` | `18` | `[-2, -1]` | `[[2, 2, 2], [2, 2, 2]]` | `6/6 PASS` |
| `vsum(P2m3, P2m5)` | `18` | `[-3, -2, -1]` | `[[1,0,1,0,1], [2,2,3,2,2], [1,2,2,2,1]]` | `6/6 PASS` |
| `vsum(B4b, P2m5)` | `18` | `[-1, 0]` | `[[2,3,4,3,2], [2,3,4,3,2]]` | `6/6 PASS` |

---

## Status: Verified vs Open

- **VERIFIED:** `42/42` hits (`146/146` slices) with `mult(t+1) ≥ 4`, `Q_fixed = True`, `dbad = 0`, `0` counterexamples; `24/24` exact matches of the `χ_j(t)·χ_k(t)` factorization law and `δ + (j - k)` shift.
- **OPEN:**
  1. Formal proof of the `χ_j(t)·χ_k(t)` law for all `(j, k) ∈ ℕ²` and arbitrary `V`-matching `T` (presumably via the `HFT` curve decomposition of `P(2j+1, -(2k+1))` under `R_y`).
  2. Why the minimal `17c` pair `T_a | P(3, -3)` produces `Q_δ(t) = 1`, i.e., exact `(t-1)²(t+1)⁴/t³`.
  3. The main conjecture `(t+1)^4 | D_δ(t)` in general.
