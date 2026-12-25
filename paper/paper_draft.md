# Classical 3D vs. 4D Concordance Invariants for Smooth Slice Genus: An Explainable Machine Learning Audit on KnotInfo

**Author:** George Karatzias (KnotAI Visuals)
**Type:** Working Paper (Phase 3)
**Related Work:** Phase 1 Survey (DOI: `10.5281/zenodo.24989032`), Phase 2 Preprint (DOI: `10.5281/zenodo.24989515`)
**Code & Reproducibility:** [GitHub URL / Zenodo DOI]

## Abstract

We evaluate how much predictive information classical three-dimensional, algebraic, and geometric knot invariants carry about the smooth four-dimensional slice genus $g_4(K)$—and crucially, whether supervised machine learning extracts signal beyond known mathematical lower and upper bounds. Extending our prior KnotInfo study (DOI: `10.5281/zenodo.24989515`), we construct a leak-free evaluation pipeline featuring: (i) explicit data auditing for missing hyperbolic volumes (torus and satellite knots), (ii) repeated stratified $5 \times 5$ cross-validation with out-of-fold aggregation and Nadeau–Bengio corrected resampled $t$-tests, (iii) out-of-distribution (OOD) generalization across crossing numbers (trained on $\le 10$ crossings, tested on $> 10$ crossings), (iv) direct comparison against fair mathematical baselines including $|\sigma(K)|/2$, $g_3(K)$, and $\max(|\sigma(K)|/2, |s(K)|/2, |\tau(K)|)$ on identical test sets, and (v) a dedicated hard-regime analysis isolating knots where $|\sigma(K)|/2 < g_4(K) < g_3(K)$ or where the combined concordance bound fails. Using a low-collinearity feature set and per-class TreeSHAP beeswarm plots ($g_4 \in \{1, 2, 3\}$) across all $N = 2{,}977$ prime knots with $\le 12$ crossings (snapshot `database_knotinfo` `2026.12.16`), we find that adding $g_3(K)$ yields a statistically significant Macro-F1 gain ($+0.0948$, $p = 0.0352$), and adding 4D concordance invariants $(s, \tau)$ raises overall OOF accuracy from $95.83\%$ to $97.87\%$ and Macro-F1 from $0.8792$ to $0.9740$ ($p = 0.0047$), closing the non-alternating accuracy gap from $7.53$ to $2.17$ percentage points. Under strict OOD crossing-number transfer (`train <= 10`, $n = 249$; `test > 10`, $n = 2{,}728$), `XGBClassifier` achieves higher accuracy than the combined concordance bound ($92.52\%$ / $94.39\%$ vs. $76.69\%$) yet *lower* Macro-F1 ($0.6047$ / $0.7351$ vs. $0.8446$), failing completely on unseen class $g_4 = 5$ ($0/8$) and on benchmark hard knots (`11n_34`, `11n_45`, and nine Lewark–McCoy 12-crossing knots). While XGBoost beats the combined lower bound on $649/692$ hard-regime knots in `SetB_3D_plus_4D`, inspection reveals that this headline count is dominated by $\sigma = s = \tau = 0, g_4 = 1$ knots where the classifier leverages the majority-class prior rather than detecting subtle concordance obstructions.

**Keywords:** Knot Theory, Smooth Slice Genus, KnotInfo, Explainable Machine Learning, TreeSHAP, Concordance Invariants, Out-of-Distribution Generalization.

## 1. Introduction

Determining the smooth four-ball slice genus $g_4(K)$ of a prime knot $K \subset S^3$ is a central problem in low-dimensional topology. Classical bounds include the Murasugi signature lower bound $|\sigma(K)|/2 \le g_4(K)$ and the Seifert genus upper bound $g_4(K) \le g_3(K)$, while modern smooth concordance invariants such as Rasmussen's $s$-invariant (from Khovanov homology) and Ozsváth–Szabó's $\tau$-invariant (from knot Floer homology) yield tighter bounds.

In earlier work (Phase 2; DOI: `10.5281/zenodo.24989515`), XGBoost trained on 12 classical features over $N = 800$ prime KnotInfo knots (test $n = 160$) achieved 98.12% exact-match accuracy (Macro-F1 $= 0.9033$, MAE $= 0.0187$), surpassing the Murasugi bound (73.75%, Macro-F1 $= 0.7311$, MAE $= 0.2625$) by $+24.37$ percentage points, Random Forest (95.62%, Macro-F1 $= 0.8563$), and MLP (89.38%, Macro-F1 $= 0.5312$). Global TreeSHAP ranked `abs_signature` (1.6309), `signature` (0.6184), `determinant` (0.4455), `volume` (0.2962), `braid_index` (0.1719), and `three_genus` (0.1450) highest, and all three test errors were non-alternating knots where XGBoost fell back to $|\sigma(K)|/2$: $10_{139}$ ($g_3=4, \sigma=-6, g_4=4 \to 3$), $11n_{45}$ ($g_3=3, \sigma=0, g_4=1 \to 0$), and $11n_9$ ($g_3=4, \sigma=-4, g_4=3 \to 2$).

However, high aggregate accuracy on that earlier benchmark can mask four methodological pitfalls: (1) trivial agreement between $|\sigma(K)|/2$ and $g_3(K)$, (2) random train/test mixing across crossing numbers, (3) collinearity from simultaneously including `signature`/`abs_signature` and `determinant`/`log_determinant`, as well as imputing `Volume = 0.0` for undefined non-hyperbolic (torus and satellite) knots, and (4) unexamined performance on the hard regime where classical and slice-torus bounds are strictly non-sharp.

This paper addresses those pitfalls directly through a reproducible experimental protocol designed to scale across prime knots up to 12–13 crossings (2,977 prime knots with $\le 12$ crossings and 12,965 with $\le 13$ crossings).

## 2. Dataset & Audit Protocol

| Crossing Range | Prime Knots | $g_4(K)$ Availability Note |
| :--- | :---: | :--- |
| $\le 12$ crossings | 2,977 | Cumulative from 3 to 12 crossings (11-crossing: 552; 12-crossing: 2,176). Smooth $g_4(K)$ is computed for all 11-crossing knots. |
| 13 crossings (only) | 9,988 | Extensive 13-crossing data and $g_4(K)$ estimates available in KnotInfo. |
| $\le 13$ crossings (total) | 12,965 | Supports stronger OOD splits (e.g., `train <= 11`, `test = 12–13`). |

Data are sourced from the KnotInfo database via the official `database_knotinfo` package (snapshot version: `2026.12.16`, exported to `data/knotinfo_data.csv` on `2026-12-25`). Before modeling, `experiment_phase3_v3.py` audits missing values in `results_v3/data_audit.json`, explicitly quantifying knots excluded due to absent `Volume`, `Genus-4D`, or `braid_index`.

- **Raw rows loaded:** `12,966` (`0_1` unknot + `12,965` prime knots up to 13 crossings)
- **Clean evaluation subset ($N$):** `2,977` (all prime knots with complete required features; **all 9,988 13-crossing knots are excluded because `braid_index` is missing for all 13-crossing entries**)
- **Missing counts across raw `12,966` rows:** `target` (`Genus-4D`): `19`, `braid_index`: `9,988`, `volume`: `1` (the unknot `0_1`), `rasmussen_s`: `1`, all other columns (`crossing`, `signature`, `genus_3d`, `determinant`, `alternating`, `tau`): `0`.
- **Dropped due to missing `Volume` (approx.):** `1`
- **Rare $g_4(K)$ classes dropped ($< 5$ samples):** `0`

We compare five feature configurations (four `SetA` ablations and one `SetB` configuration adding 4D concordance invariants):

- **`SetA_no_g3`:** `abs_signature`, `determinant`, `braid_index`, `volume`, `crossing` (ablation removing $g_3(K)$).
- **`SetA_low_collinearity`:** `SetA_no_g3` + `genus_3d` (drops redundant `signature` alongside `abs_signature`).
- **`SetA_3D_hyperbolic_full`:** includes both `signature` and `abs_signature`.
- **`SetA_no_volume_incl_nonhyp`:** removes `volume` to retain non-hyperbolic knots.
- **`SetB_3D_plus_4D`:** `SetA_low_collinearity` + `rasmussen_s` + `tau` (when available).

## 3. Evaluation Methodology

- **Fair Mathematical Baselines:** Computed on the exact same data as the models:
  - Murasugi lower bound: $|\sigma(K)|/2$
  - Seifert upper bound: $g_3(K)$
  - Combined lower bound: $\max(|\sigma(K)|/2, |s(K)|/2, |\tau(K)|)$
  - Trivial pinch fraction: fraction of knots where $|\sigma(K)|/2 = g_3(K)$.
- **Repeated Stratified $5 \times 5$ CV:** Full out-of-fold (OOF) predictions are aggregated per repeat before computing Exact-Match Accuracy, Macro-F1 (with fixed `labels=classes`), and raw-scale MAE. Variance is reported across repeats.
- **Nadeau–Bengio Corrected Resampled $t$-Tests:** Used to evaluate statistical significance of Macro-F1 differences between feature sets.
- **OOD Crossing-Number Split:** Trained on `crossing <= 10` and evaluated on `crossing > 10`. Label encoding is fit strictly on training labels; `XGBRegressor_Rounded` (MSE + `np.rint`, clipped at 0) provides a continuous baseline alongside `XGBClassifier`, `RandomForest`, and `MLP`.
- **Hard-Regime Isolation:** All knots satisfying $|\sigma(K)|/2 < g_4(K) < g_3(K)$ or $\max(|\sigma(K)|/2, |s(K)|/2, |\tau(K)|) < g_4(K)$ are exported to `hard_regime_all.csv` and `hard_regime_wins.csv`.

## 4. Results

### 4.1 Repeated CV Summary (OOF Mean ± Repeat Std, $N = 2{,}977$)

| Feature Set / Baseline | Model | OOF Accuracy | OOF Macro-F1 | OOF MAE |
| :--- | :--- | :---: | :---: | :---: |
| Baseline | $\|\sigma(K)\|/2$ | `0.7407` | `0.6453` | `0.2600` |
| Baseline | $g_3(K)$ | `0.0930` | `0.0986` | `1.8848` |
| Baseline | $\max(\|\sigma\|/2, \|s\|/2, \|\tau\|)$ | `0.7676` | `0.8469` | `0.2331` |
| `SetA_no_g3` | `XGBClassifier` | `0.9540 ± 0.0018` | `0.7766 ± 0.0146` | `0.0460 ± 0.0018` |
| `SetA_low_collinearity` | `XGBClassifier` | `0.9583 ± 0.0016` | `0.8792 ± 0.0194` | `0.0417 ± 0.0017` |
| `SetA_low_collinearity` | `XGBRegressor_Rounded` | `0.9566 ± 0.0006` | `0.8774 ± 0.0068` | `0.0434 ± 0.0006` |
| `SetA_low_collinearity` | `RandomForest` | `0.9419 ± 0.0019` | `0.8506 ± 0.0081` | `0.0581 ± 0.0019` |
| `SetA_low_collinearity` | `MLP` | `0.9102 ± 0.0012` | `0.5457 ± 0.0090` | `0.0902 ± 0.0015` |
| `SetA_3D_hyperbolic_full` | `XGBClassifier` | `0.9583 ± 0.0016` | `0.8738 ± 0.0128` | `0.0417 ± 0.0016` |
| `SetA_no_volume_incl_nonhyp` | `XGBClassifier` | `0.9553 ± 0.0025` | `0.8565 ± 0.0088` | `0.0447 ± 0.0025` |
| `SetB_3D_plus_4D` | `XGBClassifier` | `0.9787 ± 0.0010` | `0.9740 ± 0.0017` | `0.0213 ± 0.0010` |

*Alternating vs. Non-Alternating OOF Breakdown (`XGBClassifier`, `alternating_gap_v3.csv`):*
- `SetA_low_collinearity`: alternating Acc `0.9868 ± 0.0012` (F1 `0.9476 ± 0.0348`) vs. non-alternating Acc `0.9115 ± 0.0026` (F1 `0.8169 ± 0.0211`).
- `SetB_3D_plus_4D`: alternating Acc `0.9869 ± 0.0006` (F1 `0.9855 ± 0.0015`) vs. non-alternating Acc `0.9652 ± 0.0028` (F1 `0.9621 ± 0.0035`).

### 4.2 OOD Generalization (`crossing <= 10`, $n = 249$ → `crossing > 10`, $n = 2{,}728$)

- **Pinch fraction ($|\sigma(K)|/2 = g_3(K)$) on OOD set:** `0.0641` (`6.41%`; `7.15%` overall on $N = 2{,}977$)
- **Unseen $g_4(K)$ classes in test:** `[5]` ($8$ knots; `0/8` classified correctly by both `SetA` and `SetB`)

| Feature Set / Baseline | Model | OOD Accuracy | OOD Macro-F1 | OOD MAE |
| :--- | :--- | :---: | :---: | :---: |
| Baseline | $\|\sigma(K)\|/2$ | `0.7397` | `0.6437` | `0.2610` |
| Baseline | $g_3(K)$ | `0.0843` | `0.0921` | `1.9315` |
| Baseline | $\max(\|\sigma\|/2, \|s\|/2, \|\tau\|)$ | `0.7669` | `0.8446` | `0.2339` |
| `SetA_low_collinearity` | `XGBClassifier` | `0.9252` | `0.6047` | `0.0762` |
| `SetA_low_collinearity` | `XGBRegressor_Rounded` | `0.6085` | `0.4780` | `0.3955` |
| `SetA_low_collinearity` | `RandomForest` | `0.8886` | `0.5383` | `0.1125` |
| `SetA_low_collinearity` | `MLP` | `0.6353` | `0.1711` | `0.4901` |
| `SetB_3D_plus_4D` | `XGBClassifier` | `0.9439` | `0.7351` | `0.0561` |
| `SetB_3D_plus_4D` | `XGBRegressor_Rounded` | `0.6312` | `0.6125` | `0.3717` |

In the OOD confusion matrices (`fig_cm_ood_SetA_low_collinearity.png` and `fig_cm_ood_SetB_3D_plus_4D.png`), adding 4D invariants `(s, τ)` recovers class $g_4 = 4$ from `9/54` (`SetA`) to `52/54` (`SetB`), while slice vs. non-slice confusion (`0` vs. `1`: `59` true-slice knots predicted `1`, `30` true-$g_4=1$ knots predicted `0`) persists identically in both sets.

### 4.3 Hard-Regime Analysis & Statistical Tests

- **Total hard-regime entries (`hard_regime_all.csv`):** `3,605` across all 5 feature sets (`721` unique knots per set: `708` with `hard_classic` and `692` with `hard_combined`)
- **Cases where XGBoost beat combined bound (`hard_regime_wins.csv`):** `3,242` total rows across all 5 sets (`SetA_no_g3`: `648/692`, `SetA_low_collinearity`: `650/692`, `SetA_3D_hyperbolic_full`: `650/692`, `SetA_no_volume_incl_nonhyp`: `645/692`, `SetB_3D_plus_4D`: `649/692`)
- **Crucial caveat on `xgb_beats_combined`:** Inspection of `hard_regime_wins.csv` shows that the vast majority of these wins occur on knots with $\sigma = s = \tau = 0$ and true $g_4 = 1$ (e.g., `6_3`, `7_7`, `8_1`, `8_3`, `8_12`, `8_13`, `8_17`, `8_18`, `9_14`), where the classifier benefits from the $g_4 = 1$ base-rate prior rather than discovering a new 4D obstruction. On true literature hard benchmarks, both `SetA_low_collinearity` and `SetB_3D_plus_4D` fail:
  - `11n_34` (Conway, $\sigma=s=\tau=0, g_3=3, g_4=1$): both predict `0`
  - `11n_45` ($\sigma=s=\tau=0, g_3=3, g_4=1$): both predict `0`
  - `12a_787`, `12a_908`, `12a_1118`, `12a_1142`, `12a_1185`, `12n_269`, `12n_505`, `12n_598`, `12n_602`, `12n_756` ($g_4 = 2$): both predict `1`
  - `11n_9` ($\sigma = -4, g_3 = 4, g_4 = 3$): `SetA` predicts `2` (wrong), while `SetB` predicts `3` (matching `combined_pred = 3`).
- **Nadeau–Bengio $t$-test (`SetA_low_collinearity` vs. `SetA_no_g3`):** `mean_diff = +0.0948`, $t =$ `2.2325`, $p =$ `0.0352`
- **Nadeau–Bengio $t$-test (`SetB_3D_plus_4D` vs. `SetA_low_collinearity`):** `mean_diff = +0.1119`, $t =$ `3.1166`, $p =$ `0.0047`

Known hard-regime benchmarks from the literature where classical and/or slice-torus bounds fail or are insufficient:

| Knot(s) | $g_3(K)$ | $g_4(K)$ | Failure / Proof Method |
| :--- | :---: | :---: | :--- |
| `11n34` (Conway) | 3 | 1 | $\sigma = s = \tau = 0$; all classical and slice-torus bounds fail ($\max(|\sigma|/2, |s|/2, |\tau|) = 0 < g_4 = 1 < g_3 = 3$). Proven not slice by Piccirillo. |
| `11n45` | 3 | 1 | Hard 11-crossing knot in Lewark–McCoy and among the 3 errors in Phase 2. Proven smoothly and topologically by J. Collins. |
| `12a908`, `12a1118`, `12a1142`, `12a1185` | — | 2 | Alternating 12-crossing knots where $2g_4(K) = -\sigma(K)$ was insufficient; Lewark–McCoy proved $g_4 = 2$ via Goeritz matrices. |
| `12a787`, `12n269`, `12n505`, `12n598`, `12n602`, `12n756` | — | 2 | Required Taylor's lower bound $t(K)$ (Lewark–McCoy). |
| `11n80`, `12a187`, `12a230`, `12n52`, `12n63`, et al. | — | 1 | Previously unknown $g_4 \in \{1, 2\}$; resolved by Karageorghis–Swenton via unlinking band sequences. |

*Interpretation rule:* If `hard_regime_wins.csv` is non-empty (i.e., XGBoost correctly predicts $g_4(K)$ where $\max(|\sigma|/2, |s|/2, |\tau|)$ fails), that constitutes a genuine empirical finding; if empty, reporting that explicitly rigorously quantifies the limits of 3D features.

### 4.4 Explainability (Per-Class TreeSHAP)

Figures `fig_shap_beeswarm_SetA_low_collinearity_g4_{1,2,3}.png` display directional feature attributions separately for $g_4(K) \in \{1, 2, 3\}$, avoiding multiclass absolute-value averaging and signature duplication. Across all three classes, `abs_signature` is the dominant anchor, shifting monotonically across class bands: low/moderate $|\sigma|$ pushes strongly positive for $g_4 = 1$, intermediate $|\sigma|$ peaks positively for $g_4 = 2$, and high $|\sigma|$ drives $g_4 = 3$. For $g_4 = 1$, `determinant` ranks second ahead of `genus_3d`, `volume`, and `braid_index`; for $g_4 = 3$, `genus_3d` rises to second place ahead of `determinant`. Across every class, `crossing` contributes near-zero directional signal.

## 5. Discussion & Conceptual Outlook

Strictly speaking, this study is an empirical benchmark of invariant sufficiency in smooth knot concordance—not a mathematical proof or a physical theory. As a brief conceptual remark, the measurable loss of predictive power when passing from 3D/algebraic invariants to smooth 4D invariants ($g_4(K)$) echoes a broader theme in mathematical physics: in canonical quantum gravity (e.g., Loop Quantum Gravity; Rovelli & Smolin, 1988), background-independent 3D knotted states (s-knots) encode quantum geometry without an explicit coordinate time parameter $t$, while extending into smooth 4D cobordisms introduces fundamentally richer phenomena such as exotic smooth structures and the failure of the 4D $h$-cobordism theorem. We emphasize that our ML results do not model or resolve the problem of time; they serve purely to quantify the 3D-to-4D information gap on tabulated knots.

## 6. Limitations

- Empirical results are constrained by the subset of KnotInfo knots with complete exact invariants at the snapshot date.
- Hyperparameter tuning is kept minimal (fixed reasonable defaults) to prioritize transparent reproducibility.
- `XGBRegressor_Rounded` is a rounded regression baseline rather than a full cumulative-link ordinal model.

## References

1. Baez, J. C. (Ed.). (1994). *Knots and Quantum Gravity*. Oxford University Press.
2. Karageorghis, L. P., & Swenton, F. (2021). Doubly slice genera of prime knots up to 12 crossings. `arXiv:2104.10756`.
3. Khovanov, M. (2000). A categorification of the Jones polynomial. *Duke Mathematical Journal*, 101(3), 359–426.
4. Lewark, L., & McCoy, D. (2023). On calculating the slice genera of 11- and 12-crossing knots. `arXiv:1508.01098v3`.
5. Livingston, C., & Moore, A. H. *KnotInfo: Table of Knot Invariants*. https://knotinfo.org/
6. Ozsváth, P., & Szabó, Z. (2003). Knot Floer homology and the four-ball genus. *Geometry & Topology*, 7, 615–639.
7. Rasmussen, J. (2010). Khovanov homology and the slice genus. *Inventiones mathematicae*, 182(2), 419–447.
8. Rovelli, C., & Smolin, L. (1988). Knot Theory and Quantum Gravity. *Physical Review Letters*, 61(10), 1155–1158.
9. Karatzias, G. (2026a). Knot Theory and Artificial Intelligence: A Conceptual and Bibliographic Survey of Machine Learning in Low-Dimensional Topology (2019–2026). *Zenodo*, Working Paper, Dec. 2026. DOI: `10.5281/zenodo.24989032`.
10. Karatzias, G. (2026b). Predicting the Four-Dimensional Smooth Slice Genus from Classical Knot Invariants: An Explainable Machine Learning Study on KnotInfo. *Zenodo*, Preprint v1.0, Dec. 2026. DOI: `10.5281/zenodo.24989515`.
