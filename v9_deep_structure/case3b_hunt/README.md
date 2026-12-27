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

Data: `verified_5_h_slope_examples.json`.

## What This Does NOT Prove / Still Open
1. **Local slope measurement not yet re-run on all `250` `V–D` pairs:** The shared-slope labels in the table above are taken from Claude's output; we have not yet independently re-computed `vd_slopes.json` or `pure3b.json` across all `250` pairs (nor received Claude's `case3b_hunt.zip`).
2. **Not deduplicated against earlier sets:** The smallest `V–D` hits have `13` simplified crossings (e.g., `B3[-1, 2, 1, -2, -2, 1] | B3[2, -1, -1, -1, 2, 2]`), so do **not** add these `760` pairs onto the earlier `541 + 11` count until deduplicated.
3. **Empirical evidence only:** This rules out no theoretical possibility by itself; the proof of `(t+1)^4 | D(t)` remains open.

## Reproduction
```bash
python -u v9_deep_structure/case3b_hunt/verify_hits_local.py
python -u v9_deep_structure/case3b_hunt/reproduce_5_h_slope_examples.py
```
