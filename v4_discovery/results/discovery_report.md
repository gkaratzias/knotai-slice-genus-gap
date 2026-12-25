# Phase 4 (`v4_discovery`): Residual Slice-Genus Gap & Rich-Invariant Discovery Report

**Dataset:** `database_knotinfo` (`2026.12.16`) — `12,946` exact-$g_4$ prime knots ($\le 13$ crossings) and `2,977` rich knots ($\le 12$ crossings).
**Key Method Shift:** Instead of predicting $g_4(K)$ directly (which collapses on unseen high-$g_4$ classes), we predict the **non-negative residual** above the proven lower bound:

$$\Delta(K) = g_4(K) - \mathrm{LB}(K), \qquad \hat{g}_4(K) = \mathrm{LB}(K) + \hat{\Delta}(K)$$

This guarantees $\hat{g}_4(K) \ge \mathrm{LB}(K)$ and enables zero-shot extrapolation to unseen $g_4$ classes (`100%` accuracy on unseen $g_4 = 5$ in `12c` and unseen $g_4 = 6$ in `13c`).

## 1. Main Benchmark Results (`v4_discovery` vs. Old `v3` & Baselines)

| Experiment | $N$ | CV Acc | CV Macro-F1 | OOD Split | OOD Acc | OOD Macro-F1 | LB OOD F1 | Dummy Prior OOD F1 | Unseen $g_4$ Acc |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| *Old `v3` (`SetB_3D_plus_4D`, direct $g_4$)* | 2,977 | 0.9787 | 0.9740 | `<=10 -> >10` | 0.9439 | 0.7351 | 0.8446 | — | `0.00` (`g4=5`) |
| `13c_3D_base_delta3d` | 12,946 | 0.9565 | 0.9102 | `<=11 -> 12-13` | 0.9364 | 0.8019 | 0.7470 | 0.7388 | **`1.00`** (`g4=6`) |
| `13c_3D_rich_delta3d` *(+Fox–Milnor, $\sigma_\omega$, $\Sigma_n$)* | 12,946 | **0.9752** | **0.9635** | `<=11 -> 12-13` | **0.9573** | **0.8675** | 0.7470 | 0.7388 | **`1.00`** (`g4=6`) |
| `13c_4D_rich_delta4d` *(3D-rich + $s, \tau$)* | 12,946 | **0.9810** | **0.9788** | `<=11 -> 12-13` | **0.9727** | **0.9704** | 0.8583 | 0.8483 | **`1.00`** (`g4=6`) |
| `12c_poly_geom_4D_delta4d` *(+polys, CS, cusp, Turaev)* | 2,975 | **0.9839** | **0.9809** | `<=10 -> 11-12` | **0.9824** | **0.9790** | 0.8450 | 0.8234 | **`1.00`** (`g4=5`) |

## 2. Hardest Binary Discovery Probe: Slice ($g_4=0$) vs. Non-Slice ($g_4\ge 1$) when $\sigma = s = \tau = 0$

| Feature Set | $N$ ($\mathrm{LB}_{4D}=0$) | Slice Count | ROC-AUC | PR-AUC | Balanced Acc |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `13c_base_no_foxmilnor` | 3,379 | 511 (15.12%) | 0.9838 | 0.8772 | 0.9692 |
| `13c_rich_with_foxmilnor_torsion_sigfn` | 3,379 | 511 (15.12%) | **0.9902** | **0.9296** | **0.9745** |
| `12c_poly_geom_torsion_sigfn` | 831 | 158 (19.01%) | **0.9912** | **0.9565** | 0.9608 |

## 3. Genuine Discovery Signals (TreeSHAP)

- **Slice Probe (`shap_slice_probe_13c_rich_with_foxmilnor_torsion_sigfn.png`):** The model autonomously ranked **Fox–Milnor obstructions** at the very top (`det_is_square` #1, `det_odd_primes` #2, `determinant` #3, `tor2_is_square` #4), followed by **higher cyclic branched cover torsion** (`tor4_log_order`, `tor5_rank`, `tor5_log_order`, `tor3_rank`) and hyperbolic `volume`.
- **3D Residual (`shap_residual_13c_3D_rich_delta3d.png`):** **Tristram–Levine signature function jump positions & magnitude** (`sigfn_mean_abs_jump_pos`, `sigfn_last_jump`, `sigfn_max_abs`, `sigfn_first_jump`, `sigfn_gap_above_sig`) and `tor5_rank` explain the `+0.0656` OOD Macro-F1 jump (`0.8019 → 0.8675`) with **zero** 4D concordance features.
- **Rich 12c Residual (`shap_residual_12c_poly_geom_4D_delta4d.png`):** Beyond `abs_signature`, `abs_s_half`, and `det_is_square`, `sigfn_num_jumps`, `chern_simons`, `tor4_log_order`, `tor5_log_order`, `conway_l2`, and `vol_per_crossing` carry measurable residual signal.

## 4. Benchmark Knots Audit (OOF, Beating the Lower Bound)

- **`10_139` (`13c_3D_base` / `13c_3D_rich`):** `LB=3, true=4 → pred=4` (**beats `|σ|/2`**).
- **`11n_9` (`13c_3D_rich`):** `LB=2, true=3 → pred=3` (**beats `|σ|/2` using ONLY 3D + $\sigma_\omega$ + $\Sigma_n$ torsion** — missed by `13c_3D_base`!).
- **`12n_505` (`13c_4D_rich`):** `LB=1, true=2 → pred=2` (**beats `max(|σ|/2, |s|/2, |τ|)`**!).
- **`12a_908` & `12a_1185` (`12c_poly_geom_4D`):** `LB=1, true=2 → pred=2` (**beat `max(|σ|/2, |s|/2, |τ|)`**!).
- **Still unsolved (honest limit):** `11n_34` (Conway) and `11n_45` are still predicted `0` (`g4=1`) because their classical algebraic/Fox–Milnor obstructions vanish (`det_is_square = 1`).
