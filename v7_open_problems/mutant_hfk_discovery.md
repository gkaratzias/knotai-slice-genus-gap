# An Empirical Monotonicity and $\widehat{\mathrm{HFK}}_{A=0}$-Collapse Pattern Across 106 Mutant Knot Pairs ($\le 13$ Crossings)

**Author:** George Karatzias (KnotAI Visuals)
**Type:** Short Research Note / Empirical Conjecture
**Published Preprint (Zenodo):** https://zenodo.org/records/25653975 — DOI: `10.5281/zenodo.25653975`
**Data & Code:** `database_knotinfo` (`2026.12.16`) + `SnapPy 3.3.2` + `knot_floer_homology 1.2.3`
**Repository:** https://github.com/gkaratzias/knotai-slice-genus-gap

## Abstract

Using `database_knotinfo` (`2026.12.16`) together with `SnapPy 3.3.2` and `knot_floer_homology 1.2.3`, we systematically enumerate all **`106` prime knot pairs** with $\le 13$ crossings, exact known smooth slice genus $g_4(K)$, identical hyperbolic volume (tolerance $10^{-5}$), identical determinant, identical total rank of $\widehat{\mathrm{HFK}}(K)$, and strictly different Seifert genera $g_3(K_1) > g_3(K_2)$. We report two striking empirical regularities:

1. **Slice-Genus Monotonicity (`0 / 106` violations):** Across all `106` pairs, $g_4(K_1) \ge g_4(K_2)$ holds without exception (`19` pairs with $\Delta g_4 > 0$, `87` pairs with $\Delta g_4 = 0$, and **`0` pairs with $\Delta g_4 < 0$**).
2. **$\widehat{\mathrm{HFK}}_{A=0}$ Collapse Effect (`19 / 19`, $p = 8.17 \times 10^{-5}$):** Defining $a_0(K) = \operatorname{rk}\widehat{\mathrm{HFK}}(K, A=0)$, every pair with $\Delta g_4 > 0$ satisfies $\Delta a_0 = a_0(K_1) - a_0(K_2) < 0$ (**`19/19`, `100.0%`**), and the drop is nearly **twice as large** as in $\Delta g_4 = 0$ pairs (**mean $\Delta a_0 = -9.47$** vs. **$-4.82$**; Mann–Whitney $U = 352.0$, **$p = 8.169 \times 10^{-5}$**).

Both celebrated non-alternating outliers—the **Conway knot $11n_{34}$** paired with Kinoshita–Terasaka $11n_{42}$, and **$11n_{45}$** paired with $11n_{39}$—appear as the **#1 and #2 pairs** in the $\Delta g_4 > 0$ family ($\Delta g_3 = +1$, $\Delta g_4 = +1$, $\Delta a_0 = -5$, $\Delta \mathrm{Msp} = +2$). Applying the pattern to the five unsolved same-volume 13-crossing mutant families listed as uncertain in `database_knotinfo 2026.12.16` flags **`13n_3871`, `13n_3872`, `13n_3897`** ($\Delta a_0 = -9$) and **`13n_65`** ($\Delta a_0 = -5$) as strong non-slice ($g_4 = 1$) candidates, while **`13n_3936`** ($\Delta a_0 = 0$, identical $\widehat{\mathrm{HFK}}$ to two proven-slice twins) stands out as a prime slice ($g_4 = 0$) candidate.

## 1. Exact Empirical Findings ($\le 13$ Crossings)

Script: `v7_open_problems/test_mutant_hfk_law.py` (183 unique knots evaluated with exact `knot_floer_homology()`).

| Category | Pairs ($n$) | Fraction | $\Delta a_0 < 0$ | Mean $\Delta a_0$ | $\Delta \#\mathrm{gradings} > 0$ |
| :--- | :---: | :---: | :---: | :---: | :---: |
| $\Delta g_4 > 0$ (Conway/KT type) | **19** | 17.9% | **19/19 (100.0%)** | **−9.47** | **19/19 (100.0%)** |
| $\Delta g_4 = 0$ (same slice genus) | 87 | 82.1% | 74/87 (85.1%) | −4.82 | 87/87 (100.0%) |
| $\Delta g_4 < 0$ (counterexamples) | **0** | **0.0%** | — | — | — |

- **Mann–Whitney $U$ test on $\Delta a_0$ ($\Delta g_4 > 0$ vs. $\Delta g_4 = 0$):** $U = 352.0$, **$p = 8.169 \times 10^{-5}$**.

### Selected $\Delta g_4 > 0$ Pairs (Including `11n_34` and `11n_45`)

| Higher-$g_3$ Knot ($K_1$) | Lower-$g_3$ Twin ($K_2$) | $\Delta g_3$ | $\Delta g_4$ | $\Delta a_0$ | $\Delta \#\mathrm{gradings}$ | $\Delta \mathrm{Msp}$ |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| `11n_34` (Conway) | `11n_42` (KT) | +1 | +1 | −5 | +4 | +2 |
| `11n_45` | `11n_39` | +1 | +1 | −5 | +5 | +2 |
| `12n_31` | `12n_23` | +1 | +1 | −5 | +4 | +2 |
| `12n_221` | `12n_57` | +1 | +1 | −5 | +4 | +2 |
| `13n_176` | `13n_164` | +1 | +1 | −5 | +4 | +2 |
| `13n_866` | `13n_1019` | +1 | +1 | −10 | +4 | +2 |
| `13n_871` | `13n_886` | +1 | +1 | −9 | +4 | +2 |
| `13n_1096` | `13n_917` | +1 | +1 | −9 | +6 | +2 |
| `13n_1090` | `13n_939` | +1 | +1 | −10 | +5 | +2 |
| `13n_1071` | `13n_1027` | +1 | +1 | −5 | +4 | +2 |
| `13n_1287` | `13n_1313` | +1 | +1 | −10 | +4 | +2 |
| `13n_3723` | `13n_3726` | +1 | +1 | −14 | +6 | +2 |

## 2. Unsolved 13-Crossing Mutant Families in `database_knotinfo 2026.12.16`

| Family | Unsolved Knot(s) | Solved Twin(s) | $\Delta g_3$ | $\Delta a_0$ | $\Delta \#\mathrm{gr}$ | $\Delta \mathrm{Msp}$ |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: |
| `13n_65` (`[0,1]`) | `13n_65` | `13n_71` (`g4=0`) | +1 | **−5** | +4 | +2 |
| `13n_3871` (`[0,1]`) | `13n_3871`, `13n_3872`, `13n_3897` | `13n_3934`, `13n_3938` (`g4=0`) | +1 | **−9** | +4 | +2 |
| `13n_3871` (`[0,1]`) | `13n_3936` | `13n_3934`, `13n_3938` (`g4=0`) | **0** | **0** | **0** | **0** |
| `13n_459` (`[1,2]`) | `13n_459` | `13n_487` (`g4=1`) | +1 | −2 | +3 | +2 |
| `13n_863` (`[1,2]`) | `13n_863` | `13n_1016` (`g4=1`) | +1 | −2 | +4 | +2 |
| `13n_3842` (`[1,2]`) | `13n_3842` | `13n_3856` (`g4=1`) | +1 | −1 | +4 | +2 |

In **all 6/6** mutant families (including Conway/KT), every unsolved higher-$g_3$ member reproduces the exact same signature ($\Delta g_3 = +1, \Delta \mathrm{Msp} = +2, \Delta \#\mathrm{gr} \in \{+3, +4\}, \Delta a_0 < 0$). Notably, the drop $\Delta a_0 = -9$ for `13n_3871/3872/3897` matches the $\Delta g_4 > 0$ mean ($-9.47$), consistent with independent Khovanov/Steenrod-square non-sliceness evidence reported in the literature.

## 3. Formal Conjecture & Limitations

**Conjecture (Empirical, $\le 13$ crossings):** For prime hyperbolic knots $K_1, K_2$ sharing identical hyperbolic volume, determinant, and total $\widehat{\mathrm{HFK}}$ rank with $g_3(K_1) > g_3(K_2)$:
1. *(Monotonicity)* $g_4(K_1) \ge g_4(K_2)$.
2. *(Alexander-0 collapse)* Strict jumps $g_4(K_1) > g_4(K_2)$ are associated with significantly larger drops in $a_0(K) = \operatorname{rk}\widehat{\mathrm{HFK}}(K, A=0)$ than $\Delta g_4 = 0$ pairs.

**Limitations:** This is an **empirical computational study**, not a formal proof. All pairs are filtered by matching volume, determinant, and total $\widehat{\mathrm{HFK}}$ rank ($\le 13$ crossings); testing on 14–16 crossing tables and proving (or refuting) the underlying `CFK∞` mechanism remain open problems.

## Reproducibility

```bash
cd v7_open_problems
python find_mutant_twins.py
python mutant_families_hfk.py
python test_mutant_hfk_law.py
```
