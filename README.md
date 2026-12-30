# Classical 3D vs. 4D Concordance Invariants for Smooth Slice Genus

Reproducible code, data-audit utilities, and working-paper draft for evaluating where classical 3D, algebraic, and geometric knot invariants succeed or fail when predicting the smooth four-dimensional slice genus $g_4(K)$ on the KnotInfo database.

## Related Zenodo Publications

- **Phase 1 (Survey):** *Knot Theory and Artificial Intelligence: A Conceptual and Bibliographic Survey of Machine Learning in Low-Dimensional Topology (2019–2026)* — DOI: `10.5281/zenodo.24989032`
- **Phase 2 (Preprint v1.0):** *Predicting the Four-Dimensional Smooth Slice Genus from Classical Knot Invariants: An Explainable Machine Learning Study on KnotInfo* — DOI: `10.5281/zenodo.24989515`
- **Phase 4 (`v4_discovery`, Preprint):** *Residual Learning of the Smooth Slice-Genus Gap: Rediscovering Classical Obstructions and Outperforming Concordance Bounds on 12,946 Prime Knots* — [`v4_discovery/KnotAI_Phase4_Paper.pdf`](v4_discovery/KnotAI_Phase4_Paper.pdf) | [`paper_v4.tex`](v4_discovery/paper_v4.tex) | DOI: `10.5281/zenodo.25642303` ([Zenodo](https://zenodo.org/records/25642303))
- **Phase 7–9 (`v7_open_problems`, `v8_livingston_hunt`, `v9_deep_structure`, Research Note v3.2):** *Empirical $(t+1)^4$ Divisibility of $\Delta\widehat{\mathrm{HFK}}(A)$ Under 4-Strand Conway Mutation vs. a Known Genus-2 Mutant Pair* — [`v7_open_problems/KnotAI_Mutant_HFK_Note.pdf`](v7_open_problems/KnotAI_Mutant_HFK_Note.pdf) | [`mutant_hfk_discovery.md`](v7_open_problems/mutant_hfk_discovery.md) | Concept DOI: `10.5281/zenodo.25653974` (v1: `25653975`, v2.0: `25662723`, v3: `25665612`, v3.2: `25667325`; [Zenodo](https://doi.org/10.5281/zenodo.25653974))
- **Latest Preprint (v4.1, Dec 2026 — frozen):** *On $(t+1)^4$-Divisibility of Alexander-Collapsed Knot Floer Differences under Conway Mutation: Proven Reductions, Cross-Slope Grading Calibration, and Computational Evidence* — [`paper_mutation_divisibility/KnotAI_Mutant_HFK_Preprint_v4.pdf`](paper_mutation_divisibility/KnotAI_Mutant_HFK_Preprint_v4.pdf) | [`paper.tex`](paper_mutation_divisibility/paper.tex) | v4.1 DOI: `10.5281/zenodo.25770101` ([Zenodo](https://zenodo.org/records/25770101)) | v4.0 DOI: `10.5281/zenodo.25730365`
- **Paper A (Self-Contained Algebraic Theorems, 24-page Preprint, Dec 2026):** *Parity, Rank, and Half-Width Laws for Peculiar Modules over $\mathbb{F}_2$: Single-$d_2$ Vanishing and $\Gamma_0(2)$-Equivariant Structure* — [`paper_a_peculiar_modules/paper_a_full.tex`](paper_a_peculiar_modules/paper_a_full.tex) (24-page source) | [`Paper_A_Peculiar_Modules_v1.pdf`](https://zenodo.org/records/25798068/files/Paper_A_Peculiar_Modules_v1.pdf) (24-page PDF, Zenodo) | DOI: `10.5281/zenodo.25798068` ([Zenodo](https://zenodo.org/records/25798068)) | [`paper_a_peculiar_modules/Paper_A_Peculiar_Modules.pdf`](paper_a_peculiar_modules/Paper_A_Peculiar_Modules.pdf) (earlier 2-page summary) | [`LIMITATIONS.md`](LIMITATIONS.md) | [`RESULTS.md`](RESULTS.md) | [`run_reproduce.py`](run_reproduce.py)

## Current Status of the $(t+1)^4$ Conway Mutation Investigation

Full conjecture: for mirror-aligned Conway mutant knots $(K_1, K_2)$ in $S^3$, $(t+1)^4 \mid D_\delta(t)$ on every $\delta$-slice (**open**).

- **Proved (unconditional):**
  - Single-$d_2$ vanishing $H_{d_2 \neq 2}(\mathrm{Mor}(\mathfrak{r}(p/q), b_1)) = 0$ for all coprime $(p,q)$ ($p$ odd, $q \ge 0$), closing the $\chi_n(u)$ cone and Beatty/Euler closed forms (`v9_deep_structure/proof_attack_final4/sub1_single_d2_vanishing/`).
  - $\Gamma_0(2)$-equivariant rank and half-width laws for rational and irrational peculiar-module curves (`v9_deep_structure/proof_attack_final6/h3b_halfwidth_proof/`, 530/530 checks).
  - $n$-by-$n$ parity theorem showing only even-index irrational curves $i_n$ can theoretically yield multiplicity $2$ at $t=-1$ (`v9_deep_structure/proof_attack_final6/exclude_odd_ab/`).
  - Orthogonal-basis theorem for the three balanced weightings $\{w_H, w_V, w_D\}$ giving a unique two-variable shift for 4-ended tangles without closed components (`v9_deep_structure/proof_attack_final6/three_weightings_and_2comp/`).
- **Proved (conditional reduction):**
  - Slope-independence of the gluing shift $c_0(p/q) = -a_0$ from relative additivity (`[PQMod]`, Thm. 5.9), closed-link conjugation symmetry, and per-slope univariate symmetry (`v9_deep_structure/proof_attack_final5/c0_direct_proof/`).
  - Per-slope univariate conjugation symmetry from Zibrowius Theorems 0.2 & 0.9/6.1 + $\Phi_w$ collapse (`v9_deep_structure/proof_attack_final6/missing_lemma_a/`, pending Lemma A.1).
- **Primary-Source Audits:** Direct LaTeX source audits of `arXiv:1909.04267v2` (`sub2_arxiv_1909_04267_audit`), `arXiv:1712.05050v3` (`sub4_arxiv_1712_05050_audit`), and broader literature (`c0_lit_audit`).
- **Refuted Intermediate Claims:** Naive linear half-width formulas (`r(p/(p±1))` has constant $\mathrm{hw}=2$), fixed-sign $Q(t)$ for composite 2-mutation knots (`case3b_round2`), individual $f_{s,n}=\bar{f}_{s,n}$ (`P(2,-3)`), and ruling out odd $(a,b)$ via $A_w$ parity / $\Delta(1)$ / $\det(-1)$ / knot integrality.
- **Verified Computationally (0 counterexamples across all cohorts, reported separately):** $\le 14$c Conway ($541$), $14$c $\Delta g_3=0$ ($471$), `case3b_hunt` ($760$ pairs / $1{,}568$ slices), Zibrowius `kht++` non-algebraic tangles incl. $T_{\mathrm{CKMC}}$ & $T_{16n197566}\mid T_b$ ($12$), cap-trivial doubled knots ($84$, all $D=0$), pure 3b ($3{,}342$, all $D=0$), pure-$H$ probes ($488$), $v_s=v_w$ non-algebraic hits up to $30$c / $\mathrm{rk}\le 453$ ($22$ hits / $82$ slices), $102/102$ real knot closures, and $52/52$ real 2-component link closures ($\Delta_L$ / Torres symmetry).
- **Open:** Lemma A.1, elementary closed form for $\mathrm{hw}_r(p/q)$ without Beatty walks & formal cocycle proof of $2n(u+u^{-1})$, excluding even-$n$ odd-$(a,b)$ cancellations in real $\mathrm{HFT}(T)$, full $\widehat{\mathrm{HFL}}$ for 2-component links, and extension from 3D ($\widehat{\mathrm{HFK}}$) to 4D ($\mathrm{CFK}^-$, $\tau$, $g_4$).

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
│   └── .gitkeep                      # Place knotinfo_data.csv here
├── paper/
│   └── paper_draft.md                # Earlier Phase 3 working paper
├── paper_a_peculiar_modules/
│   ├── paper_a_full.tex              # Complete 24-page amsart LaTeX source (Zenodo 10.5281/zenodo.25798068)
│   ├── Paper_A_Peculiar_Modules.pdf  # Earlier 2-page executive summary PDF
│   ├── build_pdf_a.py                # ReportLab PDF builder for 2-page summary
│   ├── paper_a.tex                   # Earlier 2-page summary LaTeX source
│   └── README.md                     # Scope, DOI & reproducibility pointer
├── paper_mutation_divisibility/
│   ├── KnotAI_Mutant_HFK_Preprint_v4.pdf # Compiled v4.0 preprint PDF (for Zenodo)
│   ├── build_pdf_v4.py               # ReportLab PDF builder
│   ├── paper.tex                     # Honest arXiv-ready LaTeX preprint (Dec 2026)
│   └── README.md                     # Build & source index
├── v4_discovery/
│   ├── KnotAI_Phase4_Paper.pdf       # Phase 4 preprint PDF
│   ├── paper_v4.tex                  # Phase 4 LaTeX source
│   └── build_pdf_v4.py               # PDF builder + feature extraction scripts
├── v5_rigor/                         # Fox-Milnor & 13c rigor enrichment scripts
├── v6_conway_frontier/               # 19 unsolved knots audit & SnapPy HFK extraction
├── v7_open_problems/
│   ├── KnotAI_Mutant_HFK_Note.pdf    # Research Note v3.2 PDF
│   ├── mutant_hfk_discovery.md       # Research Note v3.2 source
│   └── build_pdf_mutant_note.py      # PDF builder
├── v8_livingston_hunt/               # 14c mutant census & verification scripts
├── v9_deep_structure/
│   ├── proof_blueprint.md            # Structural blueprint & earlier reductions
│   ├── counterexamples_and_audit/    # Audits & mirror-normalization checks
│   ├── lemma_d_hunt/                 # Lemma D searches & symmetry checks
│   ├── peculiar_modules/             # Peculiar-module computation helpers
│   ├── case3b_hunt/                  # 760 verified D-H / D-V / control pairs
│   ├── case3b_round2/                # Composite 2-mutation refutation & pure-3b tests
│   ├── zibrowius_tests/              # Non-algebraic kht++ (T_CKMC, T_16n197566, T_a, T_b) & cap-trivial
│   ├── generic_tangles/              # T_CKMC (786/8, 3 dist.), cap-trivial (35,067/14, 7 dist.), targeted T_CKMC (1,545/34, 14 dist.)
│   ├── proof_attack_blindspots/      # Initial rational-closure & χ_n reductions
│   ├── proof_attack_final/           # χ_n, Γ₀(2), Case C, and pure-3b checks
│   ├── proof_attack_final2/          # Jump probe, cross-slope lift, P(2,-3) V-vs-D asymmetry
│   ├── proof_attack_final3/          # Mapping cone, Euler/Beatty, 4n-rank, odd-ab checks
│   ├── proof_attack_final4/          # Single-d2 vanishing proof, 1909.04267 & 1712.05050 audits, 30c hunt
│   ├── proof_attack_final5/          # Literature audit & c0(p/q) slope-independence proof
│   ├── proof_attack_final6/          # Missing Lemma A, Γ₀(2) H3b laws, odd-ab parity, 3-weightings & 2-comp
│   └── results/                      # Saved JSON outputs for v9 scripts
├── results_v3/
│   └── .gitkeep                      # Auto-generated JSON, CSV & PNG outputs
├── experiment_phase3_v3.py           # Final reproducible Phase 3 experiment script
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
- Preprint (LaTeX, Dec 2026): [`paper_mutation_divisibility/paper.tex`](paper_mutation_divisibility/paper.tex)
- Note (always latest Zenodo version): https://doi.org/10.5281/zenodo.25653974
- Code and data: https://github.com/gkaratzias/knotai-slice-genus-gap

### Education
- Master of Computer Applications (MCA), Web Intelligence, International Hellenic University, 2021–2024
- Degree in Informatics, Hellenic Open University, 2011–2015
- Engineering degree, Mechanical and Electrical Engineering, 1990–1994

### Languages
Greek (native), English (C2)
