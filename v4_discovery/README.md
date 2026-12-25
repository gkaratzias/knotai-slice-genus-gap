# Phase 4 (`v4_discovery`): Residual Slice-Genus Modeling & Rich Invariants

**Published Preprint (Zenodo):** https://zenodo.org/records/25642303 — DOI: `10.5281/zenodo.25642303`

Independent, modular extension of the KnotAI Phase 3 benchmark (`v1.0` files in the repository root are untouched).

## Core Idea

Instead of predicting $g_4(K)$ directly, `v4_discovery` predicts the non-negative residual above the proven mathematical lower bound:

$$\Delta(K) = g_4(K) - \mathrm{LB}(K), \qquad \hat{g}_4(K) = \mathrm{LB}(K) + \hat{\Delta}(K)$$

This guarantees $\hat{g}_4(K) \ge \mathrm{LB}(K)$ and enables zero-shot extrapolation to unseen $g_4$ values (`100%` on unseen $g_4 = 5$ in `12c` and unseen $g_4 = 6$ in `13c`).

## Files

- `features_rich.py` — Pure-Python parsers for Tristram–Levine `signature_function`, cyclic branched cover `torsion_numbers` ($\Sigma_2..\Sigma_5$), Fox–Milnor square-determinant features, and Alexander/Jones/Conway polynomial vectors.
- `extract_knotinfo_rich.py` — Builds `data/knotinfo_rich_13c.csv` (`12,946` exact-$g_4$ prime knots $\le 13$ crossings) and `data/knotinfo_rich_12c.csv` (`2,977` knots $\le 12$ crossings).
- `run_residual_discovery.py` — Runs residual CV + strict OOD (`train <= 11 -> test = 12–13`), Dummy Prior baselines, the $\sigma = s = \tau = 0$ slice-vs-nonslice discovery probe, TreeSHAP rankings, and benchmark knot audits.
- `paper_v4_draft.md` — Working paper draft summarizing all verified `v4` findings.
- `results/` — `metrics_v4.json`, `discovery_report.md`, and TreeSHAP plots.

## Reproducibility

```bash
cd v4_discovery
python extract_knotinfo_rich.py
python run_residual_discovery.py
```
