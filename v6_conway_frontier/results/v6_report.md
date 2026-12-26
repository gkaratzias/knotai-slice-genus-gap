# Phase 6 (`v6_conway_frontier`): SnapPy 0-Surgery Geometry & Knot Floer Homology on the 605 Fox–Milnor-Passing Frontier

**Engine:** `SnapPy 3.3.2` + `knot_floer_homology 1.2.3` (`605/605` SnapPy success, `605/605` HFK success, `36s`).
**Subset:** All **`605` prime knots ($\le 13$ crossings)** where $\sigma = s = \tau = 0$ **AND** exact SymPy Fox–Milnor $\Delta_K(t) \doteq \pm t^k f(t) f(t^{-1})$ **passes** (`511` slice, `94` non-slice ghosts including Conway `11n_34`, `11n_45`, and KT mutant `11n_42`).

## 1. Exact HFK Concordance Obstruction Check

- Among all `94` Fox–Milnor-passing non-slice ghosts:
  - `|nu| > 0`: **`0/94`**
  - `|epsilon| > 0`: **`0/94`**
- All standard HFK concordance invariants ($\tau, \nu, \epsilon$) vanish identically on these `94` knots.

## 2. `5×5` Repeated Stratified CV on the `605` Frontier Knots

| Feature Set | ROC-AUC (Mean ± Std) | PR-AUC (Mean ± Std) | Bal. Acc (Mean ± Std) | `11n_34` (Conway, `g4=1`) | `11n_42` (KT, `g4=0`) | `11n_45` (`g4=1`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `v5_base` | `0.7486 ± 0.0161` | `0.9357 ± 0.0073` | `0.6651 ± 0.0194` | `0.780` *(wrong)* | `0.771` *(right)* | `0.635` *(wrong)* |
| `plus_SnapPy` | `0.7287 ± 0.0215` | `0.9337 ± 0.0072` | `0.6171 ± 0.0326` | `0.876` *(wrong)* | `0.657` *(right)* | `0.681` *(wrong)* |
| **`plus_HFK`** | **`0.7689 ± 0.0147`** | `0.9382 ± 0.0044` | **`0.6986 ± 0.0090`** | **`0.479` (RIGHT!)** | **`0.874` (RIGHT!)** | `0.701` *(wrong)* |
| `plus_SnapPy_and_HFK` | `0.7652 ± 0.0204` | **`0.9393 ± 0.0069`** | `0.6813 ± 0.0239` | `0.611` *(wrong)* | `0.871` *(right)* | `0.727` *(wrong)* |

## 3. Headline Findings

1. **Conway `11n_34` vs. Kinoshita–Terasaka `11n_42` separated out-of-fold!**
   - While complement volume (`11.219118`), 0-surgery volume (`9.280355`), cusp shape (`1.865362 + 4.340618i`), Chern–Simons (`-0.13562`), Alexander/Jones polynomials, and $\Sigma_2..\Sigma_5$ torsions are **bit-for-bit identical**, SnapPy confirms `Complements isometric?: False`, and HFK cleanly differs (`hfk_alex0_rank`: **`6` vs `11`**, `hfk_maslov_span`: **`6` vs `4`**).
   - Adding HFK bigraded rank features flips **Conway `11n_34`** from `P(slice) = 0.780` down to **`0.479` (`< 0.50` → correctly flagged non-slice!)**, while lifting **KT `11n_42`** from `0.771` up to **`0.874`** — a **`+39.5 pp` out-of-fold separation**!
2. **Top SHAP drivers (`shap_v6_plus_SnapPy_and_HFK.png`):**
   - **`hfk_num_gradings`** (#1 — number of non-zero bigraded $(M, A)$ cells in $\widehat{\mathrm{HFK}}(K)$!)
   - `cusp_im` (#2), `tor4_log_order` (#3), `vol_0surg_ratio` (#4), **`hfk_alex0_rank`** (#5).
3. **Honest caution / null results:**
   - Adding raw SnapPy 0-surgery/cusp/systole invariants alone (`plus_SnapPy`) **hurt** generalization on `N = 605` (`BalAcc = 0.6171` vs `0.6651`), likely due to variance on a small dataset.
   - `11n_45` (`g_4 = 1`) remains misclassified as slice (`P(slice) = 0.701`).
   - Importantly, an ML probability `< 0.50` (`0.479`) on `11n_34` is **NOT a mathematical proof** — it shows empirically that the bigraded rank support of $\widehat{\mathrm{HFK}}$ carries non-concordance statistical signal separating mutant twins!
