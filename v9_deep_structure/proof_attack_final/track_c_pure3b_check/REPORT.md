# Track C: Testing `f_{s,n} = f_{s,n}bar` on Real `pure3b` Tangles via Non-Rational `H`-Probes

**Workspace:** `v9_deep_structure/proof_attack_final/track_c_pure3b_check/` (no existing files outside this folder were modified).
**Python:** `c:\github\paper\knotai-slice-genus-gap\.venv\Scripts\python.exe`.
**Local external tool check:** None of `kht++`, `khtpp`, `wolframscript`, `math`, `Mathematica`, `gcc`, `g++`, `clang`, `cmake`, or `make` are installed on `PATH`. All tests below were run purely with SnapPy HFK.

---

## Executive Summary & Verdict

**Verdict on Target (#5):** **`f_{s,n} = f_{s,n}bar` does NOT hold individually for `pure3b` tangles — not even for `P(2,-3)`, `P(2,-5)`, or `P(4,-3)`!**

When we replace rational closures (which only constrain `g_s = sum chi_n (f_{s,n} - f_{s,n}bar) = 0`) with **non-rational `H`-matching probe tangles** carrying `0/1` curves (obtained by rotating `V`-tangles with `1/0` curves by `90°`), we immediately observe **`442` pure-`H` `D != 0` hits** across `Step 1` (`24`), `Step 2` (`340`), and `Step 3` (`78`) — **every single one** having `parallel_classes == ['H']` and `parallel_slopes == ['0/1']`:

- **Even `P(2,-3)`** (`5` crossings, `matching = V`, `slopes = {'0/1': 8, '1/2': 2}`, `res = 3.0e-14`) gives **`D != 0`** (`R_y, R_z`, `mult = 4`, `Q = [-2, 4, -2]`, `delta_bad = []`, `iso = distinct`) when glued to the 7-crossing `H`-matching tangle `rot90(B3[2, -1, -1, 2, 2, 1, -2])` (`slopes = {'0/1': 16, '2/3': 2}`, `res = 5.2e-14`).
- **Even `tiny_D_H`** (`8` crossings, `matching = D`, `slopes = {'0/1': 8, '1/1': 2}`) and **`P(2,-3)*v1`** (`matching = D`, `slopes = {'0/1': 8, '1/3': 2}`, `res = 2.0e-14`) give **`D != 0`** (`R_x, R_y`, `18` terms, `mult = 4`) against the **pure-`0/1` `H`-matching probe** `rot90(B3P[1, -2, -2, -2])` (`slopes = {'0/1': 54}`, `res = 6.6e-14`).
- **Every single one of the `488` total `D != 0` hits** (`442` pure-`H` + `46` mixed `D+H`) satisfies **`mult(t+1) in {4, 6}`** and **`delta_bad = []`** (every individual `delta`-slice has `mult >= 4`). **Zero `mult(t+1) = 2` counterexamples were found.**

---

## 1. PROVEN

1. **Conway mutation symmetry of `P(2,-3)` vs `P(2,-3)*v1`.** `vtwist(1)` is a vertical boundary Dehn twist that fixes slope `0/1` and maps `1/2 -> 1/3` (verified below: `P(2,-3)` has `{'0/1': 8, '1/2': 2}`, `P(2,-3)*v1` has `{'0/1': 8, '1/3': 2}`, `P(2,-3)*v-1` has `{'0/1': 8, '1/1': 2}`).
2. **Non-rational `H`-matching probes break the `g_s = 0` degeneracy.** Rational closures `Q(p/q)` weight `i_n(0/1)` by `chi_n(u) = (u^{2n}-u^{-2n})/(u^2-u^{-2})` (`chi_1 = 1, chi_2 = u^2 + u^{-2}`). Non-rational `H`-matching tangles carrying `i_m(0/1)` weight `i_n(0/1)` by `min(m, n)`, which separates `i_1` from `i_2` even for `m = 1` (`1 * (-chi_2) + 1 * 1 = 1 - u^2 - u^{-2} != 0`).
3. **Why `pure3b_general.json` saw `0/3,342` hits while `H`-probes see `442` pure-`H` hits.** In `V_H x D_H`, `0/1` (`H`) is in the third matching class (`v_s = H = v_w`), so rational-closure constraints govern it. In `H_probe x D_H` (`v_w = V`) and `H_probe x V_H` (`v_w = D`), `0/1` (`H`) is **NOT** in `v_w` (`v_s = H = match(H_probe) != v_w`). Therefore any `D != 0` with `parallel_slopes = ['0/1']` directly witnesses mutation-asymmetry of the `0/1` curve sector.

---

## 2. VERIFIED COMPUTATIONALLY

| Script | Exit | Key Verified Facts |
| --- | --- | --- |
| `01_build_and_test_probes.py` | `0` | Loaded `|V|=85 (|V_H|=52)`, `|D|=135 (|D_H|=116)`. Found `24` `V`-tangles with `1/0` slope; rotating CCW by `90°` turns `V -> H` and `1/0 -> 0/1`. Measured slopes of `28` candidates with `slopes.measure(..., cand_max=3, data_max=6)` and saved `17` verified `H`-matching probes with genuine `0/1` curves to `probes.json` (e.g., `rot90(B3P[1, -2, -2, -2])`: `{'0/1': 54}`, `res=6.6e-14`; `rot90(B3[1, 2, -1, 2, 1, -2, 1, -2])`: `{'0/1': 18}`, `res=2.1e-14`; `rot90(B3[2, -1, -1, 2, 2, 1, -2])`: `{'0/1': 16, '2/3': 2}`, `res=5.2e-14`). |
| `02_probe_pure3b_with_H.py` | `0` | Tested `17` `H`-probes against `P(2,-3), P(2,-5), P(4,-3)` (Step 1: `51` tangle pairs, `153` mutant pairs), then `6` selected `H`-probes against `40` `pure3b` `D_H`-tangles (Step 2: `240` tangle pairs, `720` mutant pairs) and `25` `pure3b` `V_H`-tangles (Step 3: `150` tangle pairs, `450` mutant pairs). Saved full results to `results_H_probes.json` (`375.71s`). |
| `03_analyze_results.py` | `0` | Separated pure-`H` hits (`parallel_classes == ['H']`) from mixed (`D+H`), verified `delta_bad == []` on all `488` hits, and verified exact slopes of `P(2,-3), P(2,-5), P(4,-3)`. |

### Exact Counts (`results_H_probes.json` + `03_analyze_results.py`)

| Experiment | Tangle pairs | Mutant pairs | Total `D != 0` hits | Pure-`H` hits (`par=['0/1']`) | Mixed `D+H` hits | `mult(t+1)` breakdown (pure-`H`) | `delta_bad` hits | Distinct non-isometric (`D != 0` / sampled `D = 0`) | Undecided (`D != 0` / sampled `D = 0`) |
| --- | ---: | ---: | ---: | ---: | ---: | --- | ---: | --- | --- |
| **Step 1:** `17` `H`-probes × `P(2,-3), P(2,-5), P(4,-3)` | 51 | 153 | 24 | **24** | 0 | `{4: 24}` | **0** | `24` / `0` (36 same) | `0` / `3` |
| **Step 2:** `6` `H`-probes × `40` `pure3b` `D_H` | 240 | 720 | 360 | **340** | 20 | `{4: 318, 6: 22}` | **0** | `290` / `24` (36 same) | `70` / `12` |
| **Step 3:** `6` `H`-probes × `25` `pure3b` `V_H` | 150 | 450 | 104 | **78** | 26 | `{4: 72, 6: 6}` | **0** | `104` / `19` (32 same) | `0` / `15` |
| **Total** | **441** | **1,323** | **488** | **442** | **46** | **`{4: 414, 6: 28}`** | **0** | **`418` / `43`** | **`70` / `30`** |

### Mutation-Action Breakdown by Probe

- **Step 1 (`V`-matching, `v_w = D`):**
  - `rot90(B3[2,-1,-1,2,2,1,-2])`, `rot90(B3[-1,2,-1,2,2,-1,-2])`, `rot90(B3P[-2,1,2,2])`, `rot90(B3P[1,-2,-1,-1])`: each `{'R_y': 3, 'R_z': 3}`.
  - `rot90(B3P[1,-2,-2,-2])` (`{'0/1': 54}`) and `rot90(B3[1,2,-1,2,1,-2,1,-2])` (`{'0/1': 18}`): **0 hits** against `P(2,-3), P(2,-5), P(4,-3)`.
- **Step 2 (`D`-matching, `v_w = V`):**
  - **All 6 probes** (including the pure-`0/1` probes `rot90(B3P[1,-2,-2,-2])` and `rot90(B3[1,2,-1,2,1,-2,1,-2])`!): each **`{'R_x': 30, 'R_y': 30}`** (`60` hits per probe, hitting `16` distinct `D_H` tangles for `rot90(B3P[1,-2,-2,-2])`).
- **Step 3 (`V`-matching, `v_w = D`):**
  - The 4 probes that were asymmetric in Step 1: each `{'R_y': 13, 'R_z': 13}`.
  - The 2 pure-`0/1` probes (`rot90(B3P[1,-2,-2,-2])` and `rot90(B3[1,2,-1,2,1,-2,1,-2])`): **0 hits** against all 25 `V_H` tangles.

### Representative Pure-`H` Hits (`delta_bad = []`)

- `rot90(B3[2,-1,-1,2,2,1,-2]) x P(2,-3)` (`R_y, R_z`): `mult = 4`, `slices = {-2: 4, -1: 4}`, `Q = [-2, 4, -2]`, `Q_slice = [-1, 2, -1]`, `D_slice = [-1, -2, 1, 4, 1, -2, -1]`, `iso = distinct`.
- `rot90(B3[2,-1,-1,2,2,1,-2]) x P(2,-5)` (`R_y, R_z`): `mult = 4`, `slices = {-3: 4, -2: 4}`, `Q = [-2, 4, -4, 4, -2]`, `Q_slice = [-1, 2, -2, 2, -1]`, `iso = distinct`.
- `rot90(B3[2,-1,-1,2,2,1,-2]) x P(4,-3)` (`R_y, R_z`): `mult = 4`, `slices = {-1: 4, 0: 4}`, `Q = [-2, 2, 0, 2, -2]`, `iso = distinct`.
- `rot90(B3[2,-1,-1,2,2,1,-2]) x D:(P(3,-5)+P(2,-5))*v-1(cr=16)` (`R_x, R_y`): `mult = 6`, `slices = {-3: 6, -2: 6}`, `Q = [2, -2, 2, -2, 0, -2, 2, -2, 2]`, `iso = distinct`.
- `rot90(B3[2,-1,-1,2,2,1,-2]) x V:pretz3(cr=14)` (`R_y, R_z`): `mult = 4`, `slices = {-2: 4, -1: 4}`, `Q = [2, 2, -2, 2, -8, 2, -2, 2, 2]`, `iso = distinct`.
- `rot90(B3[2,-1,-1,2,2,1,-2]) x D:pool(cr=16)` (`R_x, R_y`): `mult = 4`, `slices = {-1: 4, 0: 4}`, `Q = [2, 2, 6, -4, -2, -8, -2, -4, 6, 2, 2]`, `iso = distinct`.

### Crucial Diagnostic: `P(2,-3)` Closures & `rot90(B3P[1,-2,-2,-2])` Anomaly

- `Q(a/b) + P(2,-3)` (`V`-matching, `v_w = H`):
  - `Q(1/1)`: `rank = 7`, `hfk = [((-1,-1), 2), ((0,-1), 3), ((1,-1), 2)]` (i.e. `r(1/2)` gives `3`, `0/1` curves give `t^-1 + 2 + t = (u + u^-1)^2`, symmetric in `u`!).
  - `Q(3/1)`: `rank = 19`, `hfk = [((-2,-1), 1), ((-1,-1), 5), ((0,-1), 7), ((1,-1), 5), ((2,-1), 1)]` (symmetric in `u`!).
  - `Q(-1/1)`: `rank = 5`; `Q(-3/1)`: `rank = 17`; `Q(1/3)`: `rank = 9`; `Q(-1/3)`: `rank = 5`.
- Yet `rot90(B3P[1,-2,-2,-2])` (`matching = H`, `slopes = {'0/1': 54}`) gives:
  - `x P(2,-3)[V]`: `{'R_x': 0, 'R_y': 0, 'R_z': 0}`
  - `x P(2,-3)*v1[D]`: `{'R_x': 18, 'R_y': 18, 'R_z': 0}` (18 nonzero HFK diff terms!)
  - `x tiny_D_H[D]` (`{'0/1': 8, '1/1': 2}`): `{'R_x': 18, 'R_y': 18, 'R_z': 0}`
  - Mutating the probe itself `x P(2,-3)*v1[D]`: `{'R_x': 18, 'R_y': 18, 'R_z': 0}`.
  The same exact pattern holds for `rot90(B3[1,2,-1,2,1,-2,1,-2])` (`slopes = {'0/1': 18}`): `0/0/0` vs `P(2,-3)[V]`, `14/14/0` vs `P(2,-3)*v1[D]` and `tiny_D_H[D]`.

---

## 3. OPEN

1. **Direct `HFT` decomposition (`kht++` / `PQM.m`)** of `P(2,-3)`, `rot90(B3P[1,-2,-2,-2])`, and `rot90(B3[2,-1,-1,2,2,1,-2])`: not possible locally because neither `kht++` nor Wolfram/Mathematica nor a C++ compiler is installed.
2. **Explaining the `rot90(B3P[1,-2,-2,-2])` `V`-vs-`D` asymmetry** (`0/0/0` against `P(2,-3)[V]` and all 25 `V_H` tangles, vs `R_x, R_y != 0` against `P(2,-3)*v1[D]` and 16 `D_H` tangles) directly in Zibrowius's local-system convention for `i_n(0/1; P)` — in particular, how `R_x, R_y, R_z` act on the `0/1` local system when `v_w` flips between `D` and `V`.
3. **Reconciling `P(2,-3)` with `blindspots/REPORT.md`'s `g_{0/1} = 0` constraint.** Since `P(2,-3)` has `w(0/1) = 8`, it can hold at most one pair `i_1(0/1; P) ⊕ i_1(0/1; P')` (or one `i_2(0/1)`), so it cannot cancel `i_2` against `i_1` inside `g_{0/1} = 0`. Therefore the fact that `rot90(B3[2,-1,-1,2,2,1,-2]) x P(2,-3)` yields `D(t) = -2 V_t^2 (u - u^-1)^2` strongly suggests that the `g_{0/1} = 0` cancellation in `P(2,-3)` comes from **`Delta_{p/q}(0/1, 1; delta, u) = 0`** or from the exact `R_y/R_z` action on `i_1(0/1; {2,3}) ⊕ i_1(0/1; {4,1})`, which should be checked directly in the `A^\partial` `Mor` script for `v_w = H, s = 0/1`.
4. **Ruling out `mult(t+1) = 2` for arbitrary `pure3b` tangles:** all `442` pure-`H` hits found here satisfy `mult >= 4` (`414` with `mult = 4`, `28` with `mult = 6`, `0` `delta_bad`), which is consistent with `(t+1)^4 | D(t)` — proving that `f_{s,n} = f_{s,n}bar` is **NOT** the mechanism forcing `mult >= 4`, and a proof must handle `f_{s,n} != f_{s,n}bar` directly.
