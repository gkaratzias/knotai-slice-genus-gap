# Residual Learning of the Smooth Slice-Genus Gap: Rediscovering Classical Obstructions and Outperforming Concordance Bounds on 12,946 Prime Knots

**Author:** George Karatzias (KnotAI Visuals)
**Type:** Working Paper (Phase 4 — `v4_discovery`)
**Prior Work:**
- Phase 1 Survey — DOI: `10.5281/zenodo.24989032`
- Phase 2 Preprint (`N = 800`) — DOI: `10.5281/zenodo.24989515`
- Phase 3 Audit (`v1.0`, `N = 2,977`) — [GitHub `main`](https://github.com/gkaratzias/knotai-slice-genus-gap)

## Abstract

Direct classification of the smooth four-dimensional slice genus $g_4(K)$ fails to extrapolate out-of-distribution (OOD) to unseen genus values and wastes model capacity re-learning proven lower bounds. Here we reformulate the task as **residual prediction** $\Delta(K) = g_4(K) - \mathrm{LB}(K)$ with $\hat{g}_4(K) = \mathrm{LB}(K) + \hat{\Delta}(K)$, evaluated across all **`12,946` exact-$g_4$ prime knots with $\le 13$ crossings** from `database_knotinfo` (`2026.12.16`) and a rich **`2,977`-knot ($\le 12$ crossings)** subset incorporating Alexander/Jones/Conway polynomial vectors, Chern–Simons invariants, maximum cusp volume, and Turaev genus. Compared against our earlier direct-classification Phase 3 baseline (`OOD Macro-F1 = 0.7351`, `0%` on unseen $g_4 = 5$), residual modeling raises strict OOD performance to **`97.27%` accuracy / `0.9704` Macro-F1** on 13-crossing knots (`train <= 11`, $n=801$ $\to$ `test = 12–13`, $n=12,145$) and **`98.24%` accuracy / `0.9790` Macro-F1** on rich 12-crossing knots (`train <= 10` $\to$ `test = 11–12`), decisively surpassing both the proven lower bound (`0.8583` / `0.8450`) and a majority-class dummy prior (`0.8483` / `0.8234`), while achieving **`100%` zero-shot accuracy** on unseen classes ($g_4 = 5$ in `12c`, $g_4 = 6$ in `13c`). On a pure slice-vs-nonslice probe over $\sigma = s = \tau = 0$ knots (`N = 3,379`), adding cyclic branched-cover torsion, Tristram–Levine signature-function jumps, and square-determinant indicators raises ROC-AUC from `0.9838` to `0.9902` (`0.9912` on `12c`) and PR-AUC from `0.8772` to `0.9296` (`0.9565` on `12c`). TreeSHAP attribution autonomously rediscovers Fox–Milnor (`det_is_square` #1, `det_odd_primes` #2) and Tristram–Levine jump statistics as the primary classical drivers beyond $\sigma(K)$, and recovers several famous Lewark–McCoy hard benchmark knots (`11n_9` using purely 3D features, plus `12n_505`, `12a_908`, and `12a_1185` beating $\max(|\sigma|/2, |s|/2, |\tau|)$).

**Keywords:** Smooth Slice Genus, Residual Learning, KnotInfo, Fox–Milnor Condition, Tristram–Levine Signature, Cyclic Branched Covers, TreeSHAP, Out-of-Distribution Generalization.

## 1. Motivation & Methodological Shift

In Phase 3 (`v1.0`), predicting $g_4(K)$ directly on $N = 2,977$ knots ($\le 12$ crossings) revealed two structural bottlenecks:
1. **Zero extrapolation:** `XGBClassifier` achieved `0/8` (`0%`) on the unseen test class $g_4 = 5$ and dropped to `OOD Macro-F1 = 0.7351` (below the combined lower bound's `0.8446`).
2. **Missing 13-crossing data:** Requiring `braid_index` excluded all `9,988` prime 13-crossing knots.

Phase 4 (`v4_discovery`) resolves both issues without modifying any `v1.0` files:
- **Residual target:** $\Delta(K) = g_4(K) - \mathrm{LB}(K) \ge 0$, where $\mathrm{LB}_{3D}(K) = |\sigma(K)|/2$ and $\mathrm{LB}_{4D}(K) = \max(|\sigma(K)|/2, |s(K)|/2, |\tau(K)|)$. Final prediction $\hat{g}_4(K) = \mathrm{LB}(K) + \hat{\Delta}(K)$ can never violate the proven lower bound and generalizes seamlessly to unseen $g_4$ values.
- **Rich non-4D invariants:** Extracted from `database_knotinfo` (`2026.12.16`):
  - **Tristram–Levine signature function** $\sigma_\omega(K)$ (0 missing across all `12,966` knots): max $|\sigma_\omega|$, jump count, first/last/mean jump position, and gap above $|\sigma|/2$.
  - **Cyclic branched cover torsion** $H_1(\Sigma_n(K); \mathbb{Z})$ for $n \in \{2, 3, 4, 5\}$ (1 missing across `12,966` knots): rank, $\log(1 + \text{order})$, perfect-square flag, and odd-prime exponent count.
  - **Determinant arithmetic:** `det_is_square` and `det_odd_primes` (capturing the Fox–Milnor necessary condition for slice knots without hard-coding the theorem).
  - **12c polynomial & hyperbolic features:** Alexander, Jones, and Conway vector norms/spans/sign-alternation fractions, plus `chern_simons`, `max_cusp_vol`, and `turaev_genus`.

## 2. Dataset Summary

- **`knotinfo_rich_13c.csv`:** `12,946` exact-$g_4$ prime knots ($\le 13$ crossings; `86` columns).
  - $\Delta_{4D} \in \{0: 9{,}949,\; 1: 2{,}991,\; 2: 6\}$; $\Delta_{3D} \in \{0: 9{,}606,\; 1: 3{,}331,\; 2: 9\}$.
  - Hardest subset ($\mathrm{LB}_{4D} = 0$, i.e. $\sigma = s = \tau = 0$): `3,379` knots (`511` slice with $g_4 = 0$, `2,868` non-slice with $g_4 \ge 1$).
- **`knotinfo_rich_12c.csv`:** `2,977` exact-$g_4$ prime knots ($\le 12$ crossings; `86` columns, complete polynomial/geometric coverage).

## 3. Experimental Results

### 3.1 Residual Prediction vs. Direct Phase 3 & Baselines

| Experiment | $N$ | CV Acc | CV Macro-F1 | OOD Split | OOD Acc | OOD Macro-F1 | LB OOD F1 | Dummy Prior OOD F1 | Unseen $g_4$ Acc |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| *Phase 3 `v1.0` (`SetB`, direct $g_4$)* | 2,977 | 0.9787 | 0.9740 | `<=10 -> >10` | 0.9439 | 0.7351 | 0.8446 | — | `0.00` (`g4=5`) |
| `13c_3D_base_delta3d` | 12,946 | 0.9565 | 0.9102 | `<=11 -> 12–13` | 0.9364 | 0.8019 | 0.7470 | 0.7388 | **`1.00`** (`g4=6`) |
| `13c_3D_rich_delta3d` *(+Fox–Milnor, $\sigma_\omega$, $\Sigma_n$)* | 12,946 | **0.9752** | **0.9635** | `<=11 -> 12–13` | **0.9573** | **0.8675** | 0.7470 | 0.7388 | **`1.00`** (`g4=6`) |
| `13c_4D_rich_delta4d` *(3D-rich + $s, \tau$)* | 12,946 | **0.9810** | **0.9788** | `<=11 -> 12–13` | **0.9727** | **0.9704** | 0.8583 | 0.8483 | **`1.00`** (`g4=6`) |
| `12c_poly_geom_4D_delta4d` *(+polys, CS, cusp, Turaev)* | 2,975 | **0.9839** | **0.9809** | `<=10 -> 11–12` | **0.9824** | **0.9790** | 0.8450 | 0.8234 | **`1.00`** (`g4=5`) |

Two key quantitative gains stand out:
- **Zero-shot OOD generalization:** Switching from direct $g_4$ prediction to $\Delta(K)$ boosts OOD Macro-F1 by **`+0.2439`** (`0.7351` $\to$ `0.9790` on `12c`), flipping unseen-class accuracy from **`0%` to `100%`**.
- **Pure 3D discovery lift:** On `12,946` prime knots with **zero** 4D concordance features, adding Fox–Milnor arithmetic, Tristram–Levine jump stats, and $\Sigma_2..\Sigma_5$ torsion increases OOD Macro-F1 from `0.8019` to **`0.8675`** (`+0.0656`).

### 3.2 Slice vs. Non-Slice Discovery Probe ($\sigma = s = \tau = 0$)

| Feature Set | $N$ ($\mathrm{LB}_{4D} = 0$) | Slice ($g_4 = 0$) | ROC-AUC | PR-AUC | Balanced Acc |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `13c_base_no_foxmilnor` | 3,379 | 511 (15.12%) | 0.9838 | 0.8772 | 0.9692 |
| `13c_rich_with_foxmilnor_torsion_sigfn` | 3,379 | 511 (15.12%) | **0.9902** | **0.9296** | **0.9745** |
| `12c_poly_geom_torsion_sigfn` | 831 | 158 (19.01%) | **0.9912** | **0.9565** | 0.9608 |

### 3.3 TreeSHAP Findings & Topological Interpretation

- **Rediscovering Fox–Milnor (`results/shap_slice_probe_13c_rich_with_foxmilnor_torsion_sigfn.png`):** Without being given any mathematical rule, XGBoost ranks **`det_is_square` #1**, **`det_odd_primes` #2**, **`determinant` #3**, and **`tor2_is_square` #4** — autonomously isolating the Fox–Milnor necessary condition for slice knots. Higher cyclic branched-cover torsion (`tor4_log_order`, `tor5_rank`, `tor5_log_order`, `tor3_rank`) and hyperbolic `volume` supply secondary non-trivial separation.
- **Tristram–Levine jump structure (`results/shap_residual_13c_3D_rich_delta3d.png`):** Jump locations and magnitudes (`sigfn_mean_abs_jump_pos`, `sigfn_last_jump`, `sigfn_max_abs`, `sigfn_first_jump`, `sigfn_gap_above_sig`) plus `tor5_rank` drive the `+0.0656` OOD Macro-F1 gain beyond classical $\sigma(K)$ alone.
- **Geometric & polynomial residuals (`results/shap_residual_12c_poly_geom_4D_delta4d.png`):** Beyond `abs_signature`, `abs_s_half`, and `det_is_square`, `sigfn_num_jumps`, `chern_simons`, `tor4_log_order`, `tor5_log_order`, `conway_l2`, and `vol_per_crossing` contribute measurable signal beyond $(\sigma, s, \tau)$.

### 3.4 Hard Benchmark Knots (OOF, Beating Proven Lower Bounds)

| Knot | Experiment | True $g_4$ | Lower Bound | Pred $g_4$ | Beats Bound? |
| :--- | :--- | :---: | :---: | :---: | :---: |
| `10_139` | `13c_3D_base` / `13c_3D_rich` | 4 | 3 (`\|σ\|/2`) | **4** | **Yes** |
| `11n_9` | `13c_3D_rich` *(no $s, \tau$!)* | 3 | 2 (`\|σ\|/2`) | **3** | **Yes** |
| `12n_505` | `13c_4D_rich` | 2 | 1 (`max`) | **2** | **Yes** |
| `12a_908` | `12c_poly_geom_4D` | 2 | 1 (`max`) | **2** | **Yes** |
| `12a_1185` | `12c_poly_geom_4D` | 2 | 1 (`max`) | **2** | **Yes** |
| `11n_34` (Conway) | all configs | 1 | 0 (`max`) | 0 | No (honest limit) |
| `11n_45` | all configs | 1 | 0 (`max`) | 0 | No (honest limit) |

## 4. Limitations & Future Conjecture Work

- **Conway-type ghosts remain open:** `11n_34` and `11n_45` still evaluate to `0` because their Fox–Milnor and classical algebraic obstructions vanish (`det_is_square = 1`). Resolving them likely requires full polynomial factorization over $\mathbb{Z}[t, t^{-1}]$ (not just norm/span summaries), knot Floer complex data, or Rasmussen's $s$ over finite fields.
- **Next step for formal conjectures:** Extract exact decision-tree splits on `sigfn_mean_abs_jump_pos`, `tor4_log_order`, `tor5_rank`, and `chern_simons` among `det_is_square = 1` knots to formulate testable mathematical hypotheses for high-crossing tables.

## References

1. Davies, A., et al. (2021). Advancing mathematics by guiding human intuition with AI. *Nature*, 600, 70–74.
2. Fox, R. H., & Milnor, J. W. (1966). Singularities of 2-spheres in 4-space and cobordism of knots. *Osaka J. Math.*, 3, 257–267.
3. Lewark, L., & McCoy, D. (2023). On calculating the slice genera of 11- and 12-crossing knots. `arXiv:1508.01098v3`.
4. Livingston, C., & Moore, A. H. *KnotInfo: Table of Knot Invariants* (`database_knotinfo` `2026.12.16`). https://knotinfo.org/
5. Karatzias, G. (2026a). Knot Theory and Artificial Intelligence: A Conceptual and Bibliographic Survey (2019–2026). DOI: `10.5281/zenodo.24989032`.
6. Karatzias, G. (2026b). Predicting the Four-Dimensional Smooth Slice Genus from Classical Knot Invariants. DOI: `10.5281/zenodo.24989515`.
