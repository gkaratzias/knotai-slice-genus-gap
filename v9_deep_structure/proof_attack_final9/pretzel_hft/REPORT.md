# HFT probes for odd–odd pretzel tangles `P(3,-3)`, `P(3,-5)`, `P(5,-5)`

**Folder:** `v9_deep_structure/proof_attack_final9/pretzel_hft/`
**Python:** `c:\github\paper\knotai-slice-genus-gap\.venv\Scripts\python.exe`
**Status:** computational report; no files outside this folder were modified.

---

## 0. TL;DR

- **Rank laws are exact and verified** on 164 rational closures `N(Q_s + P)`
  (`s = a/b`, `a` odd, `|a|,|b| <= 10`, matching class `D` or `V`, so the closure is a knot):
  - `P(3,-3)`: `2·rank HFK = 18|a|`  (we know this already; re-verified)
  - `P(5,-5)`: `2·rank HFK = 50|a|`
  - `P(7,-7)`: `2·rank HFK = 98|a|`
  - `P(3,-5)`: `2·rank HFK = 16|a| + 2|7a + 2b|`
  - `P(5,-3)`: `2·rank HFK = 16|a| + 2|7a - 2b|`
  - `P(5,-7)`: `2·rank HFK = 48|a| + 2|5a+b| + 2|6a+b|`
  - `P(7,-5)`: `2·rank HFK = 48|a| + 2|5a-b| + 2|6a-b|`
  - `P(3,-7)`, `P(7,-3)`: **not fitted** by candidate slopes `|p|,q <= 8` (all 164 probes have nonzero residual) → **OPEN**.
- **Full bigraded HFK** was computed on 22 probes for `P(3,-3)`, `P(3,-5)`, `P(5,-5)`:
  - `P(3,-3)`: thin on all 22 probes; shape at `|a|=1` depends only on probe matching class
    (`D`: `[2,5,2]` at `A=-1..1, δ=0`; `V`: `[1,2,3,2,1]` at `A=-2..2, δ=0`).
  - `P(3,-5)`: 20/22 thin; non-thin exactly at `s=-1/5, -1/4` (two `δ`-slices each).
  - `P(5,-5)`: thin on all 22 probes; `D`-class `|a|=1`: `[6,13,6]` at `A=-1..1`;
    `V`-class `|a|=1`: `[1,2,3,4,5,4,3,2,1]` at `A=-4..4`.
  - Verification: `P(3,-3)` and `P(3,-5)` match hardcoded expected shapes exactly on all 22 probes.
- **What this says about `HFT(P)`:** the rank fits are consistent with **total weight at slope `0/1` equal to `2(2j+1)^2` for the diagonal cases** (`18, 50, 98`), i.e. `m = 9, 25, 49` if all of it sits on `r_X(0/1)` with `rank X = m`.  **However**, the full bigraded shapes show the `A`-grading is *spread* at `|a|=1`; in particular for `s=1/2` the rational closure `N(H + Q(1/2))` is the **unknot**, so a scalar-identity local system of rank `m` on a single `r(0/1)` would give `m` generators at one bigrading, not the observed spread.  Hence either the local system `X` is non-scalar/indecomposable, or `HFT` has additional slope-`0/1` components.  **Exact curve decomposition (and the `i_j, i_k` / `R_y` / `χ_jχ_k` mechanism) is OPEN.**
- **Off-diagonal cases carry extra rank-2 weight off slope `0/1`.** Canonical NNLS fits:
  `P(3,-5) = {0/1:16, 2/7:2}`, `P(5,-3) = {0/1:16, -2/7:2}`,
  `P(5,-7) = {0/1:48, 1/5:2, 1/6:2}`, `P(7,-5) = {0/1:48, -1/5:2, -1/6:2}`.
  **The rank fit is non-unique** (design matrix rank `75/88`), and the earlier D-class guess
  `0/1 + 1/3 + 1/4` for `P(3,-5)` is **refuted** at probe `s = -3/10` (`2·rank` actual `50` vs predicted `54`).
  So the off-diagonal slope content must be pinned down by full bigraded data, not rank alone.

Script: `01_hft_odd_pretzels.py` → **EXIT 0**, `118.2 s`, saved `results.json`, log `run.log`.

---

## 1. Conventions and calibration (all asserted in the script)

- `Q(a,b)` = `case3b_round2/slopes.py::Q(a,b)` has **slope `a/b`**.  Calibration:
  `Q(a,b)` matching class is: `a,b` odd → `D`; `a` even, `b` odd → `H`; `a` odd, `b` even → `V`.
- `N(Q(a,b) + Q(c,d))` is a knot iff the matching classes differ, and then
  **`rank HFK = |a·d + b·c|`**.
- **`N(H + Q(1/2))` is the unknot** (`rank 1`, 0 crossings after simplification).  This is the key
  fact used below for the `V`-class `|a|=1` shape.
- Pitfall found: `vtwist(1)` is the **crossing tangle of slope `1/1`** (`D`-matching), **not** `r(1/0)`.
  The vertical trivial tangle `r(1/0)` (`V`-matching) is `TanglePD([], [1,2,1,2])`.
  Also `slopes.Q(a,b)` is only defined for `a,b != 0`.
- Rank model: `2·rank HFK(N(Q_s + T)) = Σ_σ w_σ |a q + b p|` for `s=a/b`, curve slope `σ=p/q`.
  A single rational curve has `w=2`; an `i_1` curve has `w=4` (calibrated on `P(2,-3)`).
- `P` is `H`-matching, so only `D`-class and `V`-class probes give knots; `H`-class probes give
  2-component links and are excluded by `slopes.measure` (and here).

---

## 2. Rank laws (VERIFIED, 164 probes each)

Probe set: all `s = a/b` with `a` odd, `0 < |a| <= 10`, `0 < |b| <= 10`, `gcd(|a|,|b|)=1` → 164 knots.
`N(Q_s + P)` computed via `numerator_glue(Q_s, P)`; `rank = sum HFK`.

| Tangle `P(2j+1,-(2k+1))` | `(j,k)` | exact `2·rank` | `w_{0/1}` | NNLS extra weights | probes bad |
| --- | --- | --- | ---: | --- | ---: |
| `P(3,-3)` | (1,1) | `18|a|` | 18 | — | 0 |
| `P(5,-5)` | (2,2) | `50|a|` | 50 | — | 0 |
| `P(7,-7)` | (3,3) | `98|a|` | 98 | — | 0 |
| `P(3,-5)` | (1,2) | `16|a| + 2|7a+2b|` | 16 | `2/7: 2` | 0 |
| `P(5,-3)` | (2,1) | `16|a| + 2|7a-2b|` | 16 | `-2/7: 2` | 0 |
| `P(5,-7)` | (2,3) | `48|a| + 2|5a+b| + 2|6a+b|` | 48 | `1/5: 2, 1/6: 2` | 0 |
| `P(7,-5)` | (3,2) | `48|a| + 2|5a-b| + 2|6a-b|` | 48 | `-1/5: 2, -1/6: 2` | 0 |
| `P(3,-7)` | (1,3) | **not fitted** | — | best NNLS residual: 164/164 bad | — |
| `P(7,-3)` | (3,1) | **not fitted** | — | best NNLS residual: 164/164 bad | — |

Notes:
- The `w_{0/1}` values for diagonal cases are `2(2j+1)^2` (`18=2·9`, `50=2·25`, `98=2·49`).
- Off-diagonal `w_{0/1}`: `16 = 2·8` for `(1,2),(2,1)` and `48 = 2·24` for `(2,3),(3,2)`.
  We did **not** identify a closed formula for `w_{0/1}` as a function of `(j,k)`; observed values do
  not follow the naive `2(2j+1)(2k+1)`.
- **Non-uniqueness / refuted clean guess:** for `P(3,-5)` the candidate
  `0/1:16, 1/3:2, 1/4:2` matches many probes but **fails at `s = -3/10`**:
  `16·3 + 2|3(-3)+10| + 2|4(-3)+10| = 54`, while the true `2·rank` is `50`
  (`16·3 + 2|7(-3)+2·10| = 50`).  (Same for `P(5,-3)` with signs reversed.)  So earlier
  `measure` fits that placed weights on `1/3`, `1/5` are aliases, not established curve slopes.
- For `P(5,-7)` and `P(7,-5)` the NNLS solutions `{0/1, ±1/5, ±1/6}` are exact on all probes;
  the alternative `{0/1, ±2/9}` fails (at `(-9,-10)`).
- `P(3,-7)` and `P(7,-3)` need larger candidate slopes (or bigraded fitting); not resolved here.

---

## 3. Full bigraded HFK grids (22 probes)

`GRID_PROBES`: `1/1, -1/1, 1/3, -1/3, 3/1, -3/1, 1/5, -1/5, 3/5, 5/1` (`D`-class) and
`1/2, -1/2, 3/2, -3/2, 1/4, -1/4, 5/2, 5/4, 3/4, 7/2, 1/6, 7/4` (`V`-class).
Shapes are `A`-graded multiplicities per `δ = M - A` (spherogram convention).

### 3.1 `P(3,-3)` — VERIFIED exactly (22/22 hardcoded expected shapes)

- **Thin** on all 22 probes (one `δ`).
- At `|a|=1` the bigraded shape depends **only on the probe matching class**:
  - `D`-class (`1/1, -1/1, 1/3, -1/3, 1/5, -1/5`): `δ=0`, `A=-1..1`, `[2,5,2]` (rank 9).
  - `V`-class (`1/2, -1/2, 1/4, -1/4, 1/6`): `δ=0`, `A=-2..2`, `[1,2,3,2,1]` (rank 9).
- `|a|=3`: `D` (`3/1, 3/5`): `δ=±1`, `[2,7,9,7,2]` (rank 27); `V` (`3/2, 3/4`): `δ=±1`, `[1,3,6,7,6,3,1]`.
- `|a|=5`: `D` (`5/1`): `δ=-2`, `[2,7,9,9,9,7,2]` (rank 45); `V` (`5/2`): `δ=0`, `[1,5,10,13,10,5,1]`;
  `5/4`: `δ=2`, `[1,3,6,8,9,8,6,3,1]`.
- `|a|=7`: `7/2, 7/4`: `δ=1`, `[2,7,14,17,14,7,2]` (rank 63).
- Key: `N(H + Q(1/2))` is the unknot.  If `HFT(P(3,-3)) = r_X(0/1)` with `X` the scalar identity
  of rank 9, the `V`-class `|a|=1` closure would be 9 generators at a single `A`.  The observed
  `[1,2,3,2,1]` spread therefore rules out **scalar-identity** `X`; it does not by itself rule out an
  indecomposable rank-9 local system (or extra slope-`0/1` components).

### 3.2 `P(3,-5)` — VERIFIED exactly (22/22 hardcoded expected shapes)

- 20/22 probes thin; **non-thin at `s = -1/5` and `s = -1/4`**:
  - `-1/5`: `δ=0: [2,4,2]` (`A=-1..1`) ⊕ `δ=1: [1,1,1]` (`A=-1..1`)  (rank 11).
  - `-1/4`: `δ=-1: [1,2,1,0,1,2,1]` (`A=-3..3`) ⊕ `δ=0: [1]` (`A=0`)  (rank 9).
- `|a|=1`, `D`-class: `1/1 [4,9,4]` (rank 17), `-1/1 [3,7,3]` (13), `1/3 [5,11,5]` (21),
  `-1/3 [2,5,2]` (9), `1/5 [6,13,6]` (25), `-1/5` (11, above).  These are **not** functions of
  `|a|` alone — they depend on the sign of `s` and the `b`-denominator (unlike `P(3,-3)`).
- `|a|=1`, `V`-class: `1/2 [1,2,4,5,4,2,1]` (19), `-1/2 [1,2,2,1,2,2,1]` (11),
  `1/4 [1,2,5,7,5,2,1]` (23), `-1/4` (9, above), `1/6 [1,2,6,9,6,2,1]` (27).
- `3/1`: `δ=-1, [4,12,15,12,4]` (47); `-3/1`: `δ=1, [3,11,15,11,3]` (43).
- `5/1`: `δ=-2, [4,12,15,15,15,12,4]` (77).
- The full grids are the target against which any `HFT(P(3,-5))` decomposition must be checked
  (in particular at `-3/10` to distinguish `2/7` from `1/3+1/4`).

### 3.3 `P(5,-5)` — full grid computed (not hardcoded; rank laws asserted)

- **Thin on all 22 probes.**  `|a|=1`, `D`-class (`1/1, -1/1, 1/3, -1/3, 1/5, -1/5`):
  `δ=0`, `A=-1..1`, `[6,13,6]` (rank 25).
- `|a|=1`, `V`-class (`1/2, -1/2, 1/4, -1/4, 1/6`): `δ=0`, `A=-4..4`,
  `[1,2,3,4,5,4,3,2,1]` (rank 25) `= (1+t+t^2+t^3+t^4)^2`.
- `|a|=3`: `D` (`3/1, -3/1, 3/5`): `δ=∓1`, `[6,19,25,19,6]` (rank 75);
  `V` (`3/2, -3/2, 3/4`): `δ=∓1`, `[1,3,6,9,12,13,12,9,6,3,1]` (rank 75).
- `|a|=5`: `D` (`5/1`): `δ=-2`, `[6,19,25,25,25,19,6]` (rank 125);
  `V` (`5/2`): `δ=0`, `[1,5,10,15,20,23,20,15,10,5,1]` (rank 125);
  `5/4`: `δ=2`, `[1,3,6,10,15,18,19,18,15,10,6,3,1]`.
- `|a|=7`: `7/2, 7/4`: `δ=1`, `[2,7,14,21,28,31,28,21,14,7,2]` (rank 175).
- Empirical diagonal pattern (verified for `n=1,2` only): for `P(2n+1,-(2n+1))`,
  - `D`-class `|a|=1` shape at `A=-1..1`: `[n(n+1), 2n^2+2n+1, n(n+1)]` — `n=1: [2,5,2]`, `n=2: [6,13,6]`;
  - `V`-class `|a|=1` shape: `(1+t+...+t^{2n})^2` — `n=1: [1,2,3,2,1]`, `n=2: [1,2,3,4,5,4,3,2,1]`.
  - `P(7,-7)` was checked only at rank level (`2·rank = 98|a|`); the predicted `n=3` shapes and grid
    were **not** computed.

---

## 4. Relation to `R_y`, `χ_j(t)χ_k(t)`, and `i_j, i_k` — OPEN

- The existing law `D_{δ+(j-k)}(T | P(2j+1,-(2k+1))) = D_δ(T | P(3,-3))·χ_j(t)χ_k(t)`
  (`04`, `05`, `06`; 24/24 VERIFIED) was **not re-derived or extended** here.
- What this session adds towards that goal:
  1. The rank laws force `P(3,-3)`, `P(5,-5)`, `P(7,-7)` to have **all** curve weight on slope `0/1`:
     `w_{0/1} = 18, 50, 98`, i.e. `2(2j+1)^2 = 2(2n+1)^2` for `n=j=k`.  This is the quantitative
     shadow of `r_X(0/1)` with `rank X = (2n+1)^2` (weight `2·rank X`).
  2. Off-diagonal `P(2j+1,-(2k+1))` has `w_{0/1}` **smaller** than the diagonal value and carries
     **additional weight-2 curve content off slope `0/1`**:
     - `P(3,-5)`: `16` at `0/1` + weight `2` at `2/7` (exact rank fit; `1/3+1/4` refuted);
     - `P(5,-3)`: `16` at `0/1` + weight `2` at `-2/7`;
     - `P(5,-7)`: `48` at `0/1` + weight `2` at `1/5` and `1/6`;
     - `P(7,-5)`: `48` at `0/1` + weight `2` at `-1/5` and `-1/6`.
     A weight-2 contribution is the signature of a single rational rank-1 curve (`r(p/q)`), or a
     rank-1 combination of curves whose rank function is equivalent on the probe set.  These extra
     components are the natural candidates for producing the `χ_jχ_k` factor and the `δ`-shift
     `j-k` under `R_y`; **this is a conjecture, not verified.**
  3. The diagonal `|a|=1` bigraded shapes (Section 3) are a concrete target for identifying the
     local system `X` on `r_X(0/1)` (and for deciding whether extra slope-`0/1` components are
     needed).  They also constrain any `i_j`/`i_k` assignment: the shapes are **not** simply a
     product of two `χ`-like polynomials for `n=2` (e.g. `[6,13,6]` vs `[1,2,3,2,1]`).
- **Not established:** which components are `i_j` / `i_k` (or `b_j, d_j`), the exact local system
  matrices, and the derivation of `D_δ(T|P) = D_δ(T|P(3,-3))·χ_jχ_k` from `R_y` on `HFT(P)`.
- **What would settle it:** feed the closure grids in `results.json` into an explicit
  curve-pairing solver (e.g. build `r_X(0/1)` over `F_2` with an unknown rank-`m` matrix `X`, or a
  sum `Σ r_{X_s}(0/1) ⊕ Σ i_n(...)`), and match the 22 bigraded polynomials per tangle.  The
  `peculiar_modules` code has the pairing engine for `r(0/1)`, `i_n(0/1; P)` and rational curves, but
  a rank-`m` local-system build and a curve-decomposition search were **not** implemented here.

---

## 5. VERIFIED vs OPEN

**VERIFIED (exact computations, exit 0):**
- Calibration of `Q_slopes(a,b)` slope `a/b`, matching classes, `rank(N(Q(a,b)+Q(c,d))) = |ad+bc|`
  (19 checks), and `N(H+Q(1/2)) = unknot`.
- Exact rank laws over 164 probes for the 7 tangles listed in Section 2 (`bad = 0`).
- Exact NNLS fits and the refutation of `P(3,-5) = 0/1:16, 1/3:2, 1/4:2` at `s=-3/10`;
  exact `{0/1, 1/5, 1/6}` for `P(5,-7)` and `{0/1, -1/5, -1/6}` for `P(7,-5)`.
- Full bigraded HFK grids on 22 probes for `P(3,-3)`, `P(3,-5)`, `P(5,-5)`:
  - `P(3,-3)` and `P(3,-5)` match hardcoded expected shapes exactly (22/22 each);
  - `P(5,-5)` thin on all 22 probes with the stated shapes;
  - thinness / matching-class dependence statements of Sections 3.1–3.3.
- `P(3,-7)`, `P(7,-3)`: no exact NNLS fit within `|p|,q <= 8` (verified negative result).

**OPEN / NOT DONE:**
- Exact HFT multicurve decomposition (components, local systems, `A`- and `δ`-shifts) of
  `P(3,-3)`, `P(3,-5)`, `P(5,-5)`; in particular whether `P(3,-3)` is a single `r_X(0/1)` with an
  indecomposable rank-9 local system or has extra slope-`0/1` components.
- Identification of the off-diagonal extra weight-2 curves (only the slope-fit candidates are known;
  the rank fit is non-unique and `2/7` may not be the unique/geometric slope).
- `P(3,-7)`, `P(7,-3)` slope content (needs larger candidate set / bigraded fit).
- `P(7,-7)` full bigraded grid and the `n=3` diagonal shape prediction.
- `R_y` action, `χ_jχ_k` derivation, `i_j/i_k` identification.
- No explicit `P(2n+1,-(2k+1))` general formula was proven; only the finite data above.

---

## 6. Files & reproduction

| File | Purpose |
| --- | --- |
| `01_hft_odd_pretzels.py` | Calibration + exact rank laws + NNLS fits + full HFK grids + structural assertions. **EXIT 0**, 118.2 s. |
| `results.json` | All computed ranks/fits/shapes (machine readable). |
| `run.log` | Concise stdout of the run. |
| `REPORT.md` | This report. |

Command (from repo root):

```
.\.venv\Scripts\python.exe v9_deep_structure\proof_attack_final9\pretzel_hft\01_hft_odd_pretzels.py
```

Runtime is dominated by the 9 tangles × 164 rational closures of the rank-law block (~2 min);
the full HFK grid block takes only a few seconds.
