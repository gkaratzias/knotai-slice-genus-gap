# Missing Lemma D Hunt (`v9_deep_structure/lemma_d_hunt`)

Scripts and JSON outputs from the targeted pure-math and computational investigation of **Missing Lemma D** for 4-strand Conway mutant knots. No files in `v1`–`v8` were modified.

## Files

| File | Role | Exit / Elapsed |
| --- | --- | --- |
| `hunt_lemma_d.py` | Round 1: `B3` (len 4–8) and `B4` tangles vs. pretzels & `B3` (`HV`/`DH`/`DV`, `R_x`/`R_y`/`R_z`) | `0` / `59.0s` |
| `hunt_lemma_d_results.json` | Summary output of `hunt_lemma_d.py` | — |
| `hunt_lemma_d_round2.py` | Round 2: 139 verified 13c–14c pairs (2-var check) + Phase A (`Pretzel x Pretzel`, `Asym x Pretzel`, `Asym x Asym`) | `0` / `253.9s` |
| `hunt_lemma_d_round2.json` | Output of `hunt_lemma_d_round2.py` (stores `interesting_samples[:20]`) | — |
| `test_possibility_b.py` | Pure `Possibility B` probe: `T(2,-3)[V]` and `T(2,-5)[V]` vs. `D`-tangles | `0` / `10.5s` |
| `possibility_b_results.json` | Output of `test_possibility_b.py` (`0` hits) | — |
| `hunt_pure_vd.py` | Targeted `DV` hunt (`P3`, `P+h±1`, `PP`, `B3`, `B4`, `V*v1`) | `0` / `199.0s` |
| `hunt_pure_vd.json` | Output of `hunt_pure_vd.py` (stores `sample_hits[:30]`) | — |

## Assumed Pairing Formula and Proof Status (Cases 1, 2, 3a vs. Open Case 3b)

Cases **1**, **2**, and **3a** assume the following matching-slope `0/1` irrational-curve contribution to the bigraded HFK difference polynomial (with `δ = M - A`, `V_t = t^{1/2} + t^{-1/2}`, and **0 closed components** inside `T_1` and `T_2`):

$$\Delta P(t, d) = \sum_{n,m,d_1,d_2} \min(n,m)\, d^{d_1+d_2}\, (1 + d)\,(t + 2 + t^{-1})\,\bigl(f_{1,n,d_1}(t) - f_{1,n,d_1}(t^{-1})\bigr)\,\bigl(g_{2,m,d_2}(t) - g_{2,m,d_2}(t^{-1})\bigr),$$

where $g_2 = f_2 / V_t$, and $f_i$ comes from the multiplicity polynomials of $d_n = s_n(0/1; 4,1)$ and $b_n = s_n(0/1; 2,3)$ in Zibrowius's peculiar modules (`arXiv:1909.04267v2` / *J. Eur. Math. Soc.* 25.8 (2023), Theorem 1.9 / Theorem 7.1, with Zibrowius's $A_{\mathrm{Zib}} = 2 A_{\mathrm{knot}}$ so $t_i \mapsto t^{1/2}$).

*Note:* This pairing kernel formula was **assumed** (not independently derived from scratch from Zibrowius's curve-pairing theorem) and sanity-checked empirically on $T(2n,-(2m+1)) + T(2a+1,-(2b+1))$ (e.g. `K11n73` vs `K11n74`).

Under this assumed formula (after applying $\mathrm{PSL}_2(\mathbb{Z})$ to send the matching slope $p/q \mapsto 0/1$):

- **Case 1 (`{H, V}`)** — `T_1` has `V = {(1,2),(3,4)}`, `T_2` has `H = {(1,4),(2,3)}`: $p_{bd}(V)=0 \Rightarrow f_1 \in \mathbb{Z}[t, t^{-1}]$; $p_{bd}(H)=1$ and Theorem 7.1 coprimality gives $V_t \mid f_2 \Rightarrow g_2 = f_2/V_t \in \mathbb{Z}[t, t^{-1}]$. Hence $(t - t^{-1})$ divides both factors and $(1+d)\,t^{-3}(t-1)^2(t+1)^4 \mid \Delta P(t, d)$.
- **Case 2 (`{H, D}`)** — `T_1` has `D`-antiparallel (`{(1,3),(2,4)}`), `T_2` has `H`: $p_{bd}(D\text{-anti})=0 \Rightarrow f_1 \in \mathbb{Z}[t, t^{-1}]$; $g_2 \in \mathbb{Z}[t, t^{-1}]$. Same divisibility.
- **Case 3a (`{V, D}` with $p/q \bmod 2 \in \{V, D\}$)**: $\mathrm{PSL}_2(\mathbb{Z})$ maps `{V, D}` to `{H, V}` or `{H, D}`, reducing to Case 1 or Case 2.
- **Case 3b (`Possibility B`: `{V, D}` with $p/q = 0/1 \equiv H \bmod 2$): OPEN.** Neither tangle triggers Theorem 7.1's $V_t$-divisibility ($r(b_n)=d_n$ for both); $p_{bd}(V\text{-par})=0 \Rightarrow f_1 \in \mathbb{Z}[t, t^{-1}]$ while $p_{bd}(D\text{-par})=1 \Rightarrow f_2 \in t^{1/2}\mathbb{Z}[t, t^{-1}]$. In that orientation, for $\Delta P \in \mathbb{Z}[t^{\pm 1}, d^{\pm 1}]$, the kernel $HF(d_n,d_m)/V_t$ would have to carry a half-integer factor (e.g. $(1+d)V_t$), so a real `D`-parallel tangle with $V_t \nmid f_2$ and $f_2 \neq f_2^{-1}$ paired with a real `V`-parallel tangle with $f_1 \neq f_1^{-1}$ would give multiplicity $2$ at $t = -1$.
- **Caveat on related counterexamples (`C(1)` Case II / `C(2)` Case A):** The parent investigation also flagged counterexamples found in **`C(1)` Case II** and **`C(2)` Case A**. Those files/notes are **not** located in `v9_deep_structure/lemma_d_hunt/` and were **not** independently inspected in this subagent run; refer to the parent notes for exact statements and examples.

Additionally, the canonical $A_{\mathrm{Zib}}$ parity of $d_n$ was confirmed via rational closures and $T(2n,-(2m+1))/T(2a+1,-(2b+1))$ computations rather than by reading Zibrowius's Figure 23/25 directly, and tangles containing **closed components** were excluded.

## Exact Counts & Breakdown (Algebraic Pretzel Sums vs. `B3`/`B4`-Generated Tangles)

Across the three main hunt runs, **14,523** mutation instances were checked, yielding **314** nonzero $\Delta P$ instances (**0** counterexamples, **0** Zibrowius $\delta$-invariance violations, **0** Alexander polynomial mismatches; all 314 have `mult(t+1) >= 4`: `{4: 312, 6: 2}`):

| Run | Checked muts | Nonzero | By matching (`HV`/`DH`/`DV`) | By mut (`R_x`/`R_y`/`R_z`) | `TH` on nonzero | `mult(t+1)` | Exact algebraic pretzel vs. `B3`/`B4` split |
| --- | ---: | ---: | --- | --- | --- | --- | --- |
| `hunt_lemma_d.py` | 4,827 | 30 | 28 / 0 / 2 | 0 / 15 / 15 | `{1: 30}` | `{4: 30}` | From run log (`Phase 1`=`28`, `Phase 2`=`2`, `Phase 3`=`0`): **0** pretzel-only; **30** involving `B3` (`28` `B3 x Pretzel`, `2` `B3 x B3`); **0** `B4`. (No per-pair list saved in JSON.) |
| `hunt_lemma_d_round2.py` (Phase A) | 5,352 | 200 | 170 / 16 / 14 | 34 / 70 / 96 | `{1: 192, 2: 8}` | `{4: 200}` | **Not all non-algebraic.** From run log: Step 1 (`Pretzel x Pretzel`) = **40** algebraic pretzel-only; Step 2 (`Asym x Pretzel`) = **100** (mixed, unsaved); Step 3 (`Asym x Asym`) = **60** (mixed, unsaved). Inside the **20** saved `interesting_samples`: **8** algebraic pretzel-only, **12** involving `B3`, **0** `B4` (18 unique `(t1,t2,mut)`, 9 unique `(t1,t2)`). Full 200-pair split is **not recorded on disk**. |
| `hunt_pure_vd.py` | 4,344 | 84 | 0 / 0 / 84 | 1 / 42 / 41 | `{1: 84}` | `{4: 82, 6: 2}` | **Not all non-algebraic.** Inside the **30** saved `sample_hits`: **24** algebraic pretzel-only (`P3`, `P+h±1`, `PP`), **6** involving `B3`, **0** `B4` (30 unique `(t1,t2,mut)`, 15 unique `(t1,t2)`). Split for the remaining **54** unsaved hits is **not recorded on disk**. |
| `test_possibility_b.py` | 310 | 0 | 0 / 0 / 0 | — | — | — | 0 hits (`T(2,-3)[V]` vs. 247 `D`-tangles; `T(2,-5)[V]` vs. 120 `D`-tangles). |
| **Total (3 main runs)** | **14,523** | **314** | **198 / 16 / 100** | **35 / 127 / 152** | **`{1: 306, 2: 8}`** | **`{4: 312, 6: 2}`** | Full split across all 314 is **incomplete on disk** (160 unsaved in Round 2 Steps 2–3; 54 unsaved in `hunt_pure_vd.py`). Do **not** label all 314 as non-algebraic. |

Important caveats on tangle classification:
- **No non-algebraicity certificate was computed:** `B3`-generated tangles (3-strand braids with 1 strand closed on the outside) and `B4`-capped tangles can still simplify to rational or algebraic tangles; no JSJ or tangle-type check was run.
- **No slope classification for all 84 `DV` hits:** only `P3(3,3,-3)[D] + (P(2,-3)+H(k))[V]` (`k=-3..3`) was slope-probed, showing a unique hit at `k=+1` (slope `1/1 ≡ D mod 2`, i.e. Case 3a, not Case 3b).
- **2-variable check on 139 verified 13c–14c pairs (`hunt_lemma_d_round2.json`):** `139/139` satisfied `(1+d) | ΔP(t,d)` and `mult(t+1) ∈ {4, 6}` at `d=1`; `14/139` failed un-normalized 2-var `(t+1)^4` (`10` also failed `(t+1)^2`) due to mirror mismatch (`δ -> -δ`). Only `5/14` were individually re-checked after mirror-normalizing (all `5/5` passed); the other `9/14` were not individually re-run.

## Deduplication Status

**Deduplication has NOT yet been run:**
- These 314 nonzero mutation instances have **not** been deduplicated against the earlier **541** verified ≤14c Conway mutant pairs (`audit_542_of_542_VERIFIED.json`) or the **11** verified 15–21c algebraic-tangle pairs (`stress_test_15_22c_tangles.json`).
- They have **not** been deduplicated internally by knot isotopy / SnapPy name (multiple Klein-4 mutations `R_x`, `R_y`, `R_z` on the same `(t1, t2)` are counted separately, and `hunt_lemma_d_round2.json` contains duplicate `(t1, t2)` entries from `asym_pool`, e.g. `B3[1, 2, 1, 1]+P` vs `B3[2, 1, -2, 2, 2]*T`).
- Crossing counts in these runs were capped at `<= 20–22`.
