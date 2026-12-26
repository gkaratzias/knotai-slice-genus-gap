# Phase 5 (`v5_rigor`): Exact Fox–Milnor Factorization, `5×5` CV Significance Tests & Frontier Probe

**Dataset:** `database_knotinfo` (`2026.12.16`) — `12,946` exact-$g_4$ prime knots ($\le 13$ crossings), enriched with **exact SymPy $\mathbb{Z}[t]$ Fox–Milnor factorization** of `alexander_polynomial` (`0` missing across all `12,965` prime knots).

## 1. Exact Fox–Milnor Verification (Mathematical Sanity Check)

- **Slice knots (`g_4 = 0`):** `511` | **Failed exact Fox–Milnor:** **`0`** (100% theorem consistency).
- Among `LB_4D == 0` knots ($\sigma = s = \tau = 0$, `N = 3,379`):
  - `det_is_square == 1`: `663` (`511` slice = `77.07%`)
  - **`exact Fox–Milnor pass == 1`: `605`** (`511` slice = **`84.46%`**) — **`58` extra non-slice rejections** where `det` is a perfect square yet $\Delta_K(t) \not\doteq \pm t^k f(t) f(t^{-1})$!
  - Leaving **`94` non-slice ghosts** (including Conway `11n_34` and `11n_45`) that pass $\sigma = s = \tau = 0$ **and** exact Fox–Milnor.

## 2. Repeated Stratified `5×5` CV & Nadeau–Bengio Corrected $t$-Tests

| Configuration | $N$ | OOF Acc (Mean ± Std) | OOF Macro-F1 (Mean ± Std) |
| :--- | :---: | :---: | :---: |
| `13c_3D_base` | 12,946 | `0.9557 ± 0.0007` | `0.9055 ± 0.0027` |
| `13c_3D_rich` *(+FM-sq, $\sigma_\omega$, $\Sigma_n$)* | 12,946 | `0.9751 ± 0.0007` | `0.9620 ± 0.0016` |
| `13c_3D_rich_plus_FM` | 12,946 | `0.9760 ± 0.0005` | `0.9640 ± 0.0015` |
| `13c_4D_rich` | 12,946 | `0.9813 ± 0.0001` | `0.9790 ± 0.0002` |
| `13c_4D_rich_plus_FM` | 12,946 | `0.9821 ± 0.0004` | `0.9804 ± 0.0006` |
| `12c_4D_no_poly` | 2,975 | `0.9864 ± 0.0007` | `0.9854 ± 0.0008` |
| `12c_4D_with_poly_geom` | 2,975 | `0.9862 ± 0.0008` | `0.9851 ± 0.0009` |

**Corrected Resampled $t$-Tests (Macro-F1):**
- `13c_3D_rich` vs `13c_3D_base`: **`+0.0566`, $t = +8.042$, $p = 2.877 \times 10^{-8}$** *(overwhelmingly significant)*
- `13c_3D_rich_plus_FM` vs `13c_3D_rich`: `+0.0019`, $t = +0.992$, $p = 0.3309$ *(most power already captured by `det_is_square` + `sigfn`)*
- `13c_4D_rich` vs `13c_3D_rich`: `+0.0177`, $t = +0.423$, $p = 0.6759$
- `13c_4D_rich_plus_FM` vs `13c_4D_rich`: `+0.0014`, $t = +1.822$, $p = 0.0809$
- `12c_4D_with_poly_geom` vs `12c_4D_no_poly`: **`-0.0003`, $t = -0.339$, $p = 0.7378$** *(honest null result: poly norms + CS + cusp + Turaev add no significant gain once rich 3D+4D features are present)*

## 3. Frontier Slice vs. Non-Slice Probe (After Removing Exact Fox–Milnor!)

| Probe Subset | $N$ | Slice (`g_4 = 0`) | ROC-AUC | PR-AUC | Balanced Acc |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `all_LB0_base` | 3,379 | 511 (15.12%) | `0.9834` | `0.8722` | `0.9701` |
| `all_LB0_rich_plus_FM` | 3,379 | 511 (15.12%) | **`0.9917`** | **`0.9400`** | **`0.9775`** |
| **`FM_PASS_ONLY_13c_rich`** | **605** | **511 (84.46%)** | **`0.7638`** | **`0.9410`** | **`0.6884`** |
| `FM_PASS_ONLY_12c_poly_geom` | 175 | 158 (90.29%) | `0.6932` | `0.9520` | `0.5480` |

**Top SHAP drivers on the `605` Fox–Milnor-passing knots (`shap_fm_pass_slice_probe.png`):**
1. **`volume`** (#1 by a wide margin)
2. **`fibered`** (#2)
3. **`alex13_max_abs`** (#3)
4. `determinant`, `bridge_index`, `vol_per_crossing`, `tor3_rank`, `tor4_log_order`, `genus_3d`, `arc_index`, `crossing`, `tor4_rank`, `fm_max_factor_deg`, `tor5_log_order`, `tor2_rank`.

## 4. Shallow Decision-Tree Conjectures (`conjectures_v5.txt`)

Trained on `<= 12c` (`n = 175`), tested strictly out-of-sample on `== 13c` (`n = 430`, `82.09%` slice base rate):
- Held-out `13c`: `Acc = 0.6977`, `BalAcc = 0.5722`, `Slice Precision = 0.8495` (`1.03×` lift), `Slice Recall = 0.7677`.
- Rules flag `alternating == 0, g_3 > 2.5, fibered == 0` and `alternating == 1, volume <= 13.49` as candidate non-slice regions; the gap between shallow-tree `BalAcc = 0.5722` and full-XGBoost `0.6884` (`ROC-AUC = 0.7638`) indicates the remaining signal is genuinely **non-linear / multi-invariant**.
