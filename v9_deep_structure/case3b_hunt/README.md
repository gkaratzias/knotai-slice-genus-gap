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

## What This Does NOT Prove / Still Open
1. **No curve-slope verification yet:** The `250` `V–D` pairs are candidates for Case 3b, but we have not yet computed the actual peculiar-module immersed curves (e.g., via Zibrowius's `PQM.m` from `arXiv:1712.05050`) to confirm whether their shared curve has slope `≡ H mod 2`.
2. **Not deduplicated against earlier sets:** The smallest `V–D` hits have `13` simplified crossings (e.g., `B3[-1, 2, 1, -2, -2, 1] | B3[2, -1, -1, -1, 2, 2]`), so do **not** add these `760` pairs onto the earlier `541 + 11` count until deduplicated.
3. **Empirical evidence only:** This rules out no theoretical possibility by itself; the proof of `(t+1)^4 | D(t)` remains open.

## Reproduction
```bash
python -u v9_deep_structure/case3b_hunt/verify_hits_local.py
```
