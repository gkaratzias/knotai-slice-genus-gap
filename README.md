# Classical 3D vs. 4D Concordance Invariants for Smooth Slice Genus

Reproducible code, data-audit utilities, and working-paper draft for evaluating where classical 3D, algebraic, and geometric knot invariants succeed or fail when predicting the smooth four-dimensional slice genus $g_4(K)$ on the KnotInfo database.

## Related Zenodo Publications

- **Phase 1 (Survey):** *Knot Theory and Artificial Intelligence: A Conceptual and Bibliographic Survey of Machine Learning in Low-Dimensional Topology (2019–2026)* — DOI: `10.5281/zenodo.24989032`
- **Phase 2 (Preprint v1.0):** *Predicting the Four-Dimensional Smooth Slice Genus from Classical Knot Invariants: An Explainable Machine Learning Study on KnotInfo* — DOI: `10.5281/zenodo.24989515`
- **Phase 4 (`v4_discovery`, Preprint):** *Residual Learning of the Smooth Slice-Genus Gap: Rediscovering Classical Obstructions and Outperforming Concordance Bounds on 12,946 Prime Knots* — DOI: `10.5281/zenodo.25642303` ([Zenodo](https://zenodo.org/records/25642303))
- **Phase 7–9 (`v7_open_problems`, `v8_livingston_hunt`, `v9_deep_structure`, Research Note v3.2):** *Empirical $(t+1)^4$ Divisibility of $\Delta\widehat{\mathrm{HFK}}(A)$ Under 4-Strand Conway Mutation vs. a Known Genus-2 Mutant Pair* — Concept DOI: `10.5281/zenodo.25653974` (v1: `25653975`, v2: `25662723`; [Zenodo](https://doi.org/10.5281/zenodo.25653974))

## Key Methodological Features

- **Data Audit:** Tracks missing invariants (e.g., non-hyperbolic knots lacking hyperbolic volume) in `results_v3/data_audit.json`.
- **Fair Mathematical Baselines:** Evaluates $|\sigma(K)|/2$, $g_3(K)$, and $\max(|\sigma(K)|/2, |s(K)|/2, |\tau(K)|)$ on the exact same CV/OOD test splits as ML models.
- **Hard-Regime Isolation:** Exports knots satisfying $|\sigma(K)|/2 < g_4(K) < g_3(K)$ or $\max(|\sigma(K)|/2, |s(K)|/2, |\tau(K)|) < g_4(K)$ to `results_v3/hard_regime_all.csv` and `results_v3/hard_regime_wins.csv`.
- **Leak-Free OOD Evaluation:** Fits class label encodings strictly on the training split (`crossing <= 10`, tested on `crossing > 10`) and evaluates subgroup Macro-F1 using fixed `labels=classes` on full out-of-fold predictions.
- **Statistical Testing:** Includes Nadeau–Bengio corrected resampled $t$-tests across repeated stratified $k$-fold CV.
- **Explainability:** Outputs per-class TreeSHAP beeswarm plots (focused on $g_4 \in \{1, 2, 3\}$) using a low-collinearity feature set.

## Repository Structure

```text
knotai-slice-genus-gap/
├── data/
│   └── .gitkeep              # Place knotinfo_data.csv here
├── paper/
│   └── paper_draft.md        # Working paper ready for Overleaf / Markdown / PDF
├── results_v3/
│   └── .gitkeep              # Auto-generated JSON, CSV & PNG outputs
├── experiment_phase3_v3.py   # Final reproducible experiment script
├── requirements.txt
├── .gitignore
└── README.md
```

## Quick Start

1. Download the prime knot CSV table from [KnotInfo](https://knotinfo.org/) (or export `knotinfo_data_complete.csv` via SageMath `database_knotinfo`) and place it at `data/knotinfo_data.csv`.
2. Record the download date and verify column headers match `COL_MAP` in `experiment_phase3_v3.py`.
3. Install dependencies and run:

```bash
pip install -r requirements.txt
python experiment_phase3_v3.py
```

## Outputs (`results_v3/`)

- `data_audit.json` — missing-value & non-hyperbolic exclusion audit
- `metrics_summary_v3.json` — CV, OOD, mathematical baselines, and Nadeau–Bengio tests
- `alternating_gap_v3.csv` — alternating vs. non-alternating OOF metrics
- `hard_regime_all.csv` & `hard_regime_wins.csv` — knots where classical/concordance bounds fail
- `ood_errors_*.csv` — misclassified OOD knot names
- `fig_cm_ood_*.png` — OOD confusion matrices
- `fig_shap_beeswarm_*_g4_*.png` — per-class TreeSHAP beeswarm plots ($g_4 \in \{1, 2, 3\}$)

## Citation & License

Code and paper draft are released under CC-BY-4.0 / MIT. Please also cite the KnotInfo database when using the underlying invariant tables.

---

## Author

**George Karatzias** (KnotAI Visuals)

### Research
**Knot Floer homology of mutant knots** (independent research, 2026)  
Conjecture (unproven): for Conway mutants, $(t+1)^4$ divides the difference of the Alexander-graded $\widehat{\mathrm{HFK}}$ ranks.
- Note (always latest version): https://doi.org/10.5281/zenodo.25653974
- Code and data: https://github.com/gkaratzias/knotai-slice-genus-gap

### Education
- Master of Computer Applications (MCA), Web Intelligence, International Hellenic University, 2021–2024
- Degree in Informatics, Hellenic Open University, 2011–2015
- Engineering degree, Mechanical and Electrical Engineering, 1990–1994

### Languages
Greek (native), English (C2)
