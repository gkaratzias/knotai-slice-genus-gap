# Deep `30–46c` `v_s = v_w` Odd-`(a, b)` Hunt Report

**Workspace:** `v9_deep_structure/proof_attack_final4/sub3_deep_odd_ab_hunt/` (no files outside this folder were modified).
**Python:** `c:\github\paper\knotai-slice-genus-gap\.venv\Scripts\python.exe`.

---

## Executive Summary

We ran a deep, targeted **`30–46c` `v_s = v_w` sweep** pairing **two distinct high-rank (`rk >= 17`) asymmetric tangles** across `VxD` ($s = 0/1$), `HxD` ($s = 1/0$), and `HxV` ($s = \pm 1/1$), including `T_b`, `T_a`, `T_16n197566`, `T_CKMC` (plus `rot90`, `v(±1)`, `h(±1)` twists), and tangle sums of `B3`, `B4`, `pretz(2,-3)`, `pretz(2,-5)`.

- **Counterexamples (`mult(t+1) = 2` or `< 4`):** **`0` found.**
- **Total non-isometric `D != 0` hits (`02_deep_odd_ab_sweep.py`, `exit 0`):** **`8` hits** (all in `HxD`, pairing two **distinct** `rk >= 19` tangles including `vsum(T_16n197566, P2m3)` with verified closure rank **`453`** and `rot90(T_b)` with closure rank **`143`**).
- **Exact invariants across all `8/8` hits:**
  - `delta_bad = 0` (**`8/8`**)
  - `mult(t+1) = 4` (**`8/8`**, zero `< 4`)
  - Every individual `δ`-slice (`26/26` active slices): **`20` at `mult=4`, `6` at `mult=6`, `0` with `mult < 4`**
  - `Q(t) = D(t) / ((t-1)^2 (t+1)^4)` fixed-sign: **`8/8` (`100%`)**
  - Every individual slice `Q_δ(t)` fixed-sign: **`8/8` (`100%`)**

---

## 1. VERIFIED COMPUTATIONALLY

### 1.1 Scripts Run

| Script | Exit | Runtime | Outcome |
| --- | ---: | ---: | --- |
| `01_pool_audit.py` | `0` | `5.72s` | Built and audited `71` tangles (`H: 16`, `V: 32`, `D: 23`) with **exact** HFK-hat closure ranks (`N(T)` or `D(T)`). Verified `vsum(T_16n197566, P2m3)` (`H`, `17c`) and `hsum(T_16n197566, P2m3)` (`V`, `17c`) both have exact closure rank **`453`**. Verified `T_CKMC` (`36c`) simplifies to `17c` in closure with exact rank **`27`**. Saved [pool_audit.json](file:///c:/github/paper/knotai-slice-genus-gap/v9_deep_structure/proof_attack_final4/sub3_deep_odd_ab_hunt/pool_audit.json). |
| `02_deep_odd_ab_sweep.py` | `0` | `182.87s` | Tested distinct `rk >= 17` pairs (`H: 10`, `V: 13`, `D: 13`) in `VxD` (`80` candidates, `75s`), `HxD` (`63` candidates, `45s`), and `HxV` (`58` candidates, `45s`) for `simp_c in [30, 46]`. Stats: `{'HxD:D_eq_0': 2, 'HxD:HIT': 8, 'HxD:out_of_range_c': 1, 'HxV:D_eq_0': 4, 'VxD:D_eq_0': 5}`. All integrity asserts passed. Saved [deep_odd_ab_results.json](file:///c:/github/paper/knotai-slice-genus-gap/v9_deep_structure/proof_attack_final4/sub3_deep_odd_ab_hunt/deep_odd_ab_results.json). |
| `03_targeted_vxd_hxv_31_40c.py` | `1` | `143.57s` | Hit global `120s` budget after testing `8` `VxD` mutation pairs (all `c=[30, 30]`, all `D_eq_0`: `hsum(T_16n197566,P2m3)` paired with `vsum(P2m3,P2m5)*v(±1)` and `vsum(B3b,P2m3)`, plus `T_b | T_a*v(-1)` under `R_x, R_y`). Exited `1` solely on `assert out["total_hits"] >= 1`. Saved [targeted_vxd_hxv_results.json](file:///c:/github/paper/knotai-slice-genus-gap/v9_deep_structure/proof_attack_final4/sub3_deep_odd_ab_hunt/targeted_vxd_hxv_results.json). |

### 1.2 Exact Hit Table (`02_deep_odd_ab_sweep.py`)

| Regime | Pair (`t1 \| t2`) | Mut | `simp_c` | `rk` (`t1, t2`) | `#slices` | `mult(t+1)` | `dbad` | `Q_fixed` | `all_slices_fixed` | Slice `mult(t+1)` |
| --- | --- | --- | --- | --- | ---: | ---: | ---: | --- | --- | --- |
| `HxD` | `vsum(T_16n197566,P2m3) \| vsum(P2m3,P2m5)*v(1)` | `R_x` | `[30, 30]` | `(453, 39)` | `3` | `4` | `0` | `True` | `True` | `{'-7': 4, '-6': 4, '-5': 6}` |
| `HxD` | `vsum(T_16n197566,P2m3) \| vsum(P2m3,P2m5)*v(1)` | `R_y` | `[30, 30]` | `(453, 39)` | `3` | `4` | `0` | `True` | `True` | `{'-7': 4, '-6': 4, '-5': 6}` |
| `HxD` | `vsum(T_16n197566,P2m3) \| vsum(P2m3,P2m5)*v(-1)` | `R_x` | `[30, 30]` | `(453, 33)` | `3` | `4` | `0` | `True` | `True` | `{'-7': 4, '-6': 4, '-5': 6}` |
| `HxD` | `vsum(T_16n197566,P2m3) \| vsum(P2m3,P2m5)*v(-1)` | `R_y` | `[29, 30]` | `(453, 33)` | `3` | `4` | `0` | `True` | `True` | `{'-7': 4, '-6': 4, '-5': 6}` |
| `HxD` | `vsum(T_16n197566,P2m3) \| vsum(B3b,P2m3)` | `R_x` | `[30, 29]` | `(453, 19)` | `3` | `4` | `0` | `True` | `True` | `{'-5': 4, '-4': 4, '-3': 4}` |
| `HxD` | `vsum(T_16n197566,P2m3) \| vsum(B3b,P2m3)` | `R_y` | `[29, 30]` | `(453, 19)` | `3` | `4` | `0` | `True` | `True` | `{'-5': 4, '-4': 4, '-3': 4}` |
| `HxD` | `rot90(T_b) \| T_a*v(-1)` | `R_x` | `[30, 30]` | `(143, 83)` | `4` | `4` | `0` | `True` | `True` | `{'-5': 4, '-4': 4, '-3': 4, '-2': 6}` |
| `HxD` | `rot90(T_b) \| T_a*v(-1)` | `R_y` | `[30, 30]` | `(143, 83)` | `4` | `4` | `0` | `True` | `True` | `{'-5': 4, '-4': 4, '-3': 4, '-2': 6}` |

### 1.3 Distribution of `(#slices, mult(t+1), Q_fixed, max_crossings)`

| `#slices` | `mult(t+1)` | `Q_fixed` | `max_crossings` | Count |
| ---: | ---: | --- | ---: | ---: |
| `3` | `4` | `True` | `30` | `6` |
| `4` | `4` | `True` | `30` | `2` |

- **`mult(t+1)` histogram (total):** `{4: 8}`
- **`mult(t+1)` histogram (all 26 active `δ`-slices):** `{4: 20, 6: 6}`
- **`Q_fixed`:** `8/8` (`100%` fixed-sign on total `D(t)` and `100%` fixed-sign on every individual slice)
- **`delta_bad > 0`:** `0/8`
- **Combined with prior `lemma4_no_odd_ab_real` (`16` hits):** **`24/24` `v_s = v_w` hits** (`90/90` active `δ`-slices) have `mult(t+1) >= 4`, `delta_bad = 0`, and `Q_fixed = True`.

---

## 2. OPEN

1. **No `D != 0` hits reached above `simp_c = 30` (`31–46c`):** Under the ~180s budget, `hfk_laurent` on `30c` `VxD`/`HxV` pairs already took `6–47s` per mutation check, so the `31–46c` tier (including `T_CKMC` paired with `vsum(P2m3,P2m5)*v(±1)` or `B4b`) was **not** completed inside the time budget.
2. **All `13` `VxD` and `4` `HxV` mutation checks completed here returned `D_eq_0`:** Finding additional `D != 0` `VxD` hits beyond `T_b | T_a*v(1)` (from `lemma4_no_odd_ab_real`) and testing `31–46c` `T_CKMC` / `T_b` / `vsum(T_16n197566, P2m3)` pairs requires a longer compute budget or parallel subprocess workers.
3. **Theoretical proof forbidding `mult(t+1) = 2` (`M_odd` / `(a=2, b=1)` with `M=N=2`) in real `HFT(T)` modules:** Remains **open**.
