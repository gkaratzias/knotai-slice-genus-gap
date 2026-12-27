# Case 3b Targeted Hunt (`D`-tangles paired with `H`/`V` tangles)

Targeted computational search (originally run by Claude and independently re-verified locally) for potential `(t+1)^2`-only counterexamples among `D`-tangle Conway mutants, including `V–D` pairs (candidates for Case 3b).

## Files
- `search_d_tangles.py` — original search script (uses `hunt_lemma_d.py` and `test_possibility_b.py` from `../lemma_d_hunt/`; original `sys.path` points to `/tmp/rerun`).
- `verify_hits.py` — original re-verification script (re-runs with `simplify("global")`; original `sys.path` points to `/tmp/rerun` and `/tmp/t2`).
- `mutant_hits.jsonl` — raw output (`778` lines, `760` unique `(kind, t1, t2)` triples).
- `verify_hits_local.py` — portable local re-verification script pointing directly to `../lemma_d_hunt/`, with progress logging and assertions.
- `verify_summary.json` — machine-readable output of `verify_hits_local.py`.

## Locally Verified Results (`verify_hits_local.py`, exit code `0`)
Recomputed directly from SnapPy knot diagrams simplified with `"global"` (different diagrams from the original `"basic"` search run):

- Total JSONL lines: `778` (`760` unique `(kind, t1, t2)` triples)
- Zibrowius $\delta$-graded invariance violations: **`0`**
- Multiplicity mismatches vs. `mutant_hits.jsonl`: **`0`**
- Pairs with `(t+1)`-multiplicity `< 4`: **`0`**

| Group | `mult(t+1) = 4` | `mult(t+1) = 6` | `mult(t+1) = 2` | Distinct diff polys | Distinct `T2` names |
|---|---:|---:|---:|---:|---:|
| `D HD` | `376` | `10` | `0` | `142` | `86` |
| `D VD` | `244` | `6` | `0` | `101` | `57` |
| `control DH` | `16` | `0` | `0` | `7` | `2` |
| `control DV` | `12` | `0` | `0` | `6` | `4` |
| `control HV` | `32` | `0` | `0` | `16` | `4` |
| `control VH` | `62` | `2` | `0` | `29` | `6` |
| **Total** | **`742`** | **`18`** | **`0`** | — | — |

## Independently Reproduced 5 `H`-Slope `V–D` Examples (`reproduce_5_h_slope_examples.py`, exit code `0`)
All 5 explicit `V–D` examples reported from Claude's slope classification were constructively reproduced locally (`5/5` exact `D(t)` matches including sign, `0` $\delta$-invariance violations):

| # | Mut. | Match | Simp. crossings | Shared slopes (reported) | Exact `D(t)` factorization |
|---:|---|---|---:|---|---|
| 1 | `R_y` | `(V, D)` | `[18, 18]` | `['D', 'H']` | `(t+1)^4 (t-1)^2 · [-4]` |
| 2 | `R_y` | `(V, D)` | `[19, 19]` | `['D', 'H']` | `(t+1)^4 (t-1)^2 · [2, 0, 2]` |
| 3 | `R_x` | `(V, D)` | `[19, 21]` | `['H', 'V']` | `(t+1)^4 (t-1)^2 · [2, 0, 2, 0, 2]` |
| 4 | `R_y` | `(V, D)` | `[19, 19]` | `['D', 'H']` | `(t+1)^4 (t-1)^2 · [2, 2, 4, 2, 4, 2, 2]` |
| 5 | `R_y` | `(V, D)` | `[20, 20]` | `['D', 'H']` | `(t+1)^4 (t-1)^2 · [4, 4, 4, 4, 4]` |

Data: `verified_5_h_slope_examples.json`, `slopes_5_examples.json`.

## Local Rational-Closure HFK Rank Probe (`slopes_local.py`, exit code `0`)
Using `numerator_glue(T, rational_tangle(p, q))`, all 10 tangles in the 5 examples show strong `rk(HFK-hat)` minima at `0/1` (`H`) consistent with Claude's reported shared `H` slope:
- `Ex#1`: `t1` `0/1: 9, -1/1: 9` (vs `1/1: 27, 2/1: 45`); `t2` `0/1: 27` (vs `2/1: 63, 1/2: 99, -1/2: 189`)
- `Ex#2`: `t1` `0/1: 5` (vs `1/1: 15, -1/1: 21`); `t2` `0/1: 9` (vs `1/2: 43, -2/1: 81, 2/1: 99, -1/2: 117`)
- `Ex#3`: `t1` `0/1: 9` (vs `-1/1: 43, 1/1: 45`); `t2` `0/1: 9` (vs `2/1: 25, 1/2: 27, -2/1: 27, -1/2: 45`)
- `Ex#4`: `t1` `0/1: 9, 1/1: 9` (vs `-1/1: 27, -2/1: 45`); `t2` `0/1: 9` (vs `1/2: 43, -2/1: 81, 2/1: 99, -1/2: 117`)
- `Ex#5`: `t1` `0/1: 9` (vs `-1/1: 27, 1/1: 45`); `t2` `0/1: 27` (vs `2/1: 63, 1/2: 99, -1/2: 189`)

Raw crossing buckets across all `760` unique pairs in `mutant_hits.jsonl`:
- `<=14`: `10`, `15-19`: `194`, `>=20`: `556` (raw diagram crossings, not minimal crossing number).

## What This Does NOT Prove / Still Open
1. **No exact `PQM.m` immersed-curve decomposition yet:** `slopes_local.py` provides consistent rational-closure `rk(HFK-hat)` profiles (minima at `0/1`), not exact fitted peculiar-module weights across all `250` `V–D` pairs.
2. **Not deduplicated by isometry against earlier sets:** Although `750/760` pairs have raw crossing count `>=15`, minimal crossing number could be lower; do **not** add these `760` pairs onto `541 + 11` until deduplicated by knot identity.
3. **Empirical evidence only:** This rules out no theoretical possibility by itself; the proof of `(t+1)^4 | D(t)` remains open.

## Deep 2-Variable `Delta P(t, d)` & Quotient `Q(t)` Analysis (`analyze_760_deep.py`, exit code `0`)
Across all `760` unique chirality-aligned pairs (`1,568` total active $\delta$-slices):
- `(d + 1) | Delta P(t, d)`: **`760 / 760`** (expected from equal Alexander polynomial)
- Active $\delta$-slices per pair: **`{2: 712, 3: 48}`** (`712/760` are two identical adjacent slices; `48/760` have **3 active $\delta$-slices**, thickness $\ge 2$)
- Per-$\delta$-slice `(t+1)`-multiplicity (across all **`1,568`** individual slices!): **`{4: 1484, 6: 84}`** (**`0`** slices below `4`)
- Summed `D(t)` `(t+1)`-multiplicity: **`{4: 742, 6: 18}`** (**`0`** pairs below `4`)
- `|Delta g3|` distribution: **`{0: 466, 1: 182, 2: 106, 3: 6}`**
- `min(simp_crossings) <= 14`: **`40 / 760`** (`720 / 760` have simplified crossing count `>= 15`)
- **Quotient `Q(t) = D(t) / ((t - 1)^2 (t + 1)^4)` (`98` distinct polynomials):**
  - all even: **`760 / 760`**
  - palindromic: **`760 / 760`**
  - **fixed sign (all `>= 0` or all `<= 0`): `760 / 760`** (`0` sign-changing quotients!)
  - Top quotients: `[2, 2, 4, 2, 2]` (`80`), `[2, 0, 2]` (`68`), `[2]` (`48`), `[2, 2, 2]` (`48`), `[2, 0, 4, 0, 2]` (`42`).

Data: `deep_760_structure.json`.

## Fixed-Sign `Q(t)` Check on `14c` `Δg3 = 0` (`check_Q_fixed_sign_14c.py`, exit code `0`)
Across all `4,080` matching-volume/Alexander/rank/genus `14c` non-alternating knot pairs (`471` with `D(t) != 0`, `942` active $\delta$-slices; `not_delta_invariant = 0`):
- `summed D(t) mult(t+1)`: `{4: 447, 6: 24}`
- `Q(t)` all even: **`471 / 471`**, palindromic: **`471 / 471`**, **fixed sign: `471 / 471`** (`5` distinct forms: `[2]`×376, `[2,2,2]`×52, `[2,4,2]`×24, `[2,0,2]`×17, `[4]`×2)
- Per-$\delta$-slice (`942` slices): `mult(t+1) = {4: 894, 6: 48}`, **`Q_d(t)` fixed sign: `942 / 942`**

Combined fixed-sign `Q(t)` observation (note: `760` set not yet deduplicated by isometry against `541` + `471`, and `471` set is not constructively verified as Conway mutants):
- `541 / 541` (`≤14c` `Δg3 > 0` verified Conway mutants, `algebraic_factor_hunt.json`)
- `471 / 471` (`14c` `Δg3 = 0`, `q_fixed_sign_14c_dg3_zero.json`)
- `760 / 760` (`D`-tangle / `V–D` / control hunt up to `26c`, `deep_760_structure.json`)

## Reproduction
```bash
python -u v9_deep_structure/case3b_hunt/verify_hits_local.py
python -u v9_deep_structure/case3b_hunt/reproduce_5_h_slope_examples.py
python -u v9_deep_structure/case3b_hunt/slopes_local.py
python -u v9_deep_structure/case3b_hunt/analyze_760_deep.py
python -u v9_deep_structure/case3b_hunt/check_Q_fixed_sign_14c.py
```
