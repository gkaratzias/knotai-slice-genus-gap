# Empirical Monotonicity and Middle-Grading ($\widehat{\mathrm{HFK}}_{A=0}, \widehat{\mathrm{HFK}}_{M=0}$) Collapse Across 4,622 Mutant Knot Pairs ($\le 14$ Crossings)

**Author:** George Karatzias (KnotAI Visuals)
**Version:** v2 (December 2026) — Corrects `(A, M)` grading label from v1 and adds exhaustive 14-crossing scan & Livingston pretzel check
**Published Preprint (Zenodo, v1):** https://zenodo.org/records/25653975 — DOI: `10.5281/zenodo.25653975`
**Data & Code:** `database_knotinfo` (`2026.12.16`) + `SnapPy 3.3.2` + `knot_floer_homology 1.2.3`
**Repository:** https://github.com/gkaratzias/knotai-slice-genus-gap

> **Erratum (v1 → v2):** In v1, our parser unpacked `knot_floer_homology()["ranks"]` keys as `(m, a)` rather than the library's true `(a, m)` ordering. Thus v1's reported values labeled `HFK_{A=0}` were actually `HFK_{M=0}` (Maslov grading $M = 0$). In v2 we report **both** the true Alexander-grading-0 rank $a_0(K) = \operatorname{rk}\widehat{\mathrm{HFK}}(K, A=0)$ and the true Maslov-grading-0 rank $m_0(K) = \operatorname{rk}\widehat{\mathrm{HFK}}(K, M=0)$. All statistical conclusions remain intact, and the true $a_0$ drop is **100.0% (`542/542`)** across every $\Delta g_3 > 0$ pair at $\le 14$ crossings, while $m_0$ provides the sharper discriminant between $\Delta g_4 > 0$ and $\Delta g_4 = 0$ ($p = 8.17 \times 10^{-5}$ vs. $p = 6.30 \times 10^{-3}$).

## Abstract

Using `database_knotinfo` (`2026.12.16`), `SnapPy 3.3.2`, and `knot_floer_homology 1.2.3`, we enumerate: (i) all **`106` prime knot pairs** ($\le 13$ crossings) with exact known smooth slice genus $g_4(K)$, identical hyperbolic volume (tol. $10^{-5}$), identical determinant, identical total $\widehat{\mathrm{HFK}}$ rank, and $g_3(K_1) > g_3(K_2)$; and (ii) all **`4,516` verified mutant-candidate pairs** from an exhaustive scan of all **`91,616` non-alternating 14-crossing prime knots** in `HTLinkExteriors` (filtered by $|\Delta\mathrm{vol}| \le 10^{-6}$, 0-surgery volume match $\le 10^{-5}$, exact Alexander polynomial, exact total $\widehat{\mathrm{HFK}}$ rank, and non-isometry).

1. **Slice-genus monotonicity ($\le 13$c, `0 / 106` violations):** $g_4(K_1) \ge g_4(K_2)$ holds in every pair (`19` with $\Delta g_4 > 0$, `87` with $\Delta g_4 = 0$, **`0` with $\Delta g_4 < 0$**). At 14 crossings, $|\tau|$ never differed across all **`4,516`** verified pairs (`4,080` with $\Delta g_3 = 0$, `436` with $\Delta g_3 > 0$).
2. **Middle-grading collapse (`542 / 542` for $\Delta a_0 < 0$):** Defining $a_0 = \operatorname{rk}\widehat{\mathrm{HFK}}(A=0)$ and $m_0 = \operatorname{rk}\widehat{\mathrm{HFK}}(M=0)$, **every single** $\Delta g_3 > 0$ pair at $\le 13$c (`106/106`) and 14c (`436/436`) exhibits $\Delta a_0 < 0$ (mean $-15.13$ at 14c). At $\le 13$c, $\Delta g_4 > 0$ pairs show strictly larger drops in both $a_0$ (mean **$-13.89$** vs. **$-10.07$**, $U = 503.5$, $p = 6.30 \times 10^{-3}$) and $m_0$ (`19/19 = 100%` vs. `74/87 = 85.1%`, mean **$-9.47$** vs. **$-4.82$**, $U = 352.0$, **$p = 8.17 \times 10^{-5}$**).
3. **Livingston pretzel check:** For the 5-strand family $P(3, -3, 7, 5, -5)$ vs. $P(3, 5, -3, -5, 7)$ suggested by Prof. Charles Livingston, all 12 distinct cyclic/reversal permutations are pairwise non-isometric yet share identical volume (`25.26596393`), 0-surgery volume (`24.17966534`), $\det = 225$, Alexander polynomial $12t^2 - 56t + 89 - 56t^{-1} + 12t^{-2}$, and full $\widehat{\mathrm{HFK}}$ ($g_3 = 2, \tau = \nu = \varepsilon = 0$, rank `609`, $a_0 = 233$, $m_0 = 209$).

## 1. Exact Empirical Findings ($\le 13$ Crossings, `106` Pairs)

Script: `v7_open_problems/test_mutant_hfk_law.py` (output saved to `v7_open_problems/results/mutant_hfk_law_corrected.json`).

| Category | Pairs ($n$) | $\Delta a_0 < 0$ | Mean $\Delta a_0$ | $\Delta m_0 < 0$ | Mean $\Delta m_0$ | $\Delta \#\mathrm{gr} > 0$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| $\Delta g_4 > 0$ (Conway/KT type) | **19** | **19/19 (100.0%)** | **−13.89** | **19/19 (100.0%)** | **−9.47** | **19/19** |
| $\Delta g_4 = 0$ (same slice genus) | 87 | 87/87 (100.0%) | −10.07 | 74/87 (85.1%) | −4.82 | 87/87 |
| $\Delta g_4 < 0$ (counterexamples) | **0** | — | — | — | — | — |

- Mann–Whitney $U$ ($\Delta g_4 > 0$ vs. $\Delta g_4 = 0$): **$\Delta a_0$:** $U = 503.5, p = 0.00630$ | **$\Delta m_0$:** $U = 352.0, p = 8.169 \times 10^{-5}$.

### Representative $\Delta g_4 > 0$ Pairs

| $K_1$ (higher $g_3$) | $K_2$ (lower $g_3$) | $\Delta g_3$ | $\Delta g_4$ | $\Delta a_0$ | $\Delta m_0$ | $\Delta \#\mathrm{gr}$ | $\Delta \mathrm{Msp}$ |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `11n_34` (Conway) | `11n_42` (KT) | +1 | +1 | −8 | −5 | +4 | +2 |
| `11n_45` | `11n_39` | +1 | +1 | −8 | −5 | +5 | +3 |
| `12n_31` | `12n_23` | +1 | +1 | −8 | −5 | +4 | +2 |
| `12n_221` | `12n_57` | +1 | +1 | −8 | −5 | +4 | +2 |
| `13n_176` | `13n_164` | +1 | +1 | −8 | −5 | +4 | +2 |
| `13n_866` | `13n_1019` | +1 | +1 | −16 | −10 | +4 | +2 |
| `13n_871` | `13n_886` | +1 | +1 | −12 | −9 | +4 | +2 |
| `13n_1096` | `13n_917` | +1 | +1 | −12 | −9 | +6 | +3 |
| `13n_1090` | `13n_939` | +1 | +1 | −16 | −10 | +5 | +3 |
| `13n_1071` | `13n_1027` | +1 | +1 | −8 | −5 | +4 | +2 |
| `13n_1287` | `13n_1313` | +1 | +1 | −16 | −10 | +4 | +2 |
| `13n_3723` | `13n_3726` | +1 | +1 | −20 | −14 | +6 | +3 |

## 2. Exhaustive 14-Crossing Census (`91,616` Prime Non-Alternating Knots)

Script: `v8_livingston_hunt/hunt_14c_verified_mutants.py` (`493.7s`, saved to `v8_livingston_hunt/results/census_14c_verified_mutants.json`).

| Metric | Count / Result |
| :--- | :---: |
| Non-alternating 14c prime knots scanned (`HTLinkExteriors`) | **91,616** |
| Unique knots with $\widehat{\mathrm{HFK}}$ computed | 9,018 |
| Raw same-volume ($< 10^{-5}$) + same total-rank pairs | 4,526 |
| **Verified mutant-candidate pairs** (exact $\Delta_K(t)$, $\lvert\Delta\mathrm{vol}\rvert \le 10^{-6}$, 0-surgery $\le 10^{-5}$, non-isometric) | **4,516** |
| Pairs with $\Delta g_3 = 0$ (all have identical $\lvert\tau\rvert$) | 4,080 (`0` $\lvert\tau\rvert$ diffs) |
| Pairs with $\Delta g_3 > 0$ (all have identical $\lvert\tau\rvert$) | **436** (`0` $\lvert\tau\rvert$ diffs) |
| $\Delta a_0 < 0$ ($A = 0$) among $\Delta g_3 > 0$ pairs | **436 / 436 (100.0%)**, mean **−15.13** |
| $\Delta m_0 < 0$ ($M = 0$) among $\Delta g_3 > 0$ pairs | 366 / 436 (83.9%), mean −7.84 |

## 3. Unsolved 13-Crossing Mutant Families (`database_knotinfo 2026.12.16`)

| Family | Unsolved Knot(s) | Solved Twin(s) | $\Delta g_3$ | $\Delta a_0$ | $\Delta m_0$ | $\Delta \#\mathrm{gr}$ | $\Delta \mathrm{Msp}$ |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| `13n_65` (`[0,1]`) | `13n_65` | `13n_71` (`g4=0`) | +1 | **−8** | **−5** | +4 | +2 |
| `13n_3871` (`[0,1]`) | `13n_3871`, `13n_3872`, `13n_3897` | `13n_3934`, `13n_3938` (`g4=0`) | +1 | **−12** | **−9** | +4 | +2 |
| `13n_3871` (`[0,1]`) | `13n_3936` | `13n_3934`, `13n_3938` (`g4=0`) | **0** | **0** | **0** | **0** | **0** |
| `13n_459` (`[1,2]`) | `13n_459` | `13n_487` (`g4=1`) | +1 | −4 | −2 | +3 | +2 |
| `13n_863` (`[1,2]`) | `13n_863` | `13n_1016` (`g4=1`) | +1 | −4 | −2 | +4 | +2 |
| `13n_3842` (`[1,2]`) | `13n_3842` | `13n_3856` (`g4=1`) | +1 | −12 | −1 | +4 | +2 |

## 4. Limitations & Open Problems

- This is an **empirical computational study**, not a formal proof.
- At 14 crossings, $\tau$ is only a lower bound on $g_4$; `0` differences in $|\tau|$ do **not** rule out a $g_4$ counterexample to monotonicity.
- Because total $\widehat{\mathrm{HFK}}$ rank is fixed across every pair while Alexander support expands when $\Delta g_3 > 0$, some interior-grading rank drop is algebraically expected; understanding *why* $a_0$ drops in `542/542 (100%)` pairs and why $m_0$ separates $\Delta g_4 > 0$ from $\Delta g_4 = 0$ ($p = 8.17 \times 10^{-5}$) remains open.
- Distinguishing Livingston's $P(3,5,-3,-5,7)$ from slice $P(3,-3,7,5,-5)$ requires invariants beyond $\widehat{\mathrm{HFK}}$ (e.g., Casson–Gordon or Khovanov $s$).

## Acknowledgments

We thank **Prof. Charles Livingston** (Indiana University) for insightful correspondence, for pointing out the pretzel knot family $P(3,-3,7,5,-5)$ vs. $P(3,5,-3,-5,7)$, and for encouraging the counterexample search beyond 13 crossings.

## Reproducibility

```bash
python v7_open_problems/mutant_families_hfk.py
python v7_open_problems/test_mutant_hfk_law.py
python v8_livingston_hunt/check_livingston_pretzel.py
python v8_livingston_hunt/hunt_14c_verified_mutants.py
```
