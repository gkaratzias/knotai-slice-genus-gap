# Literature Audit: Relative → Absolute Alexander Grading for `CFT^∂(T)` / `HFT(T)` Under Tangle Gluing

**Date:** 2026-12-28
**Scope:** Primary arXiv e-print `.tex` sources downloaded into `$env:TEMP\c0_lit_audit\` (nothing saved inside the git repo).
**Core Question:** Does any paper by Zibrowius, Kotelskiy–Watson–Zibrowius (`KWZ`), Ozsváth–Szabó, Petkova–Vértesi, or Hanselman–Rasmussen–Watson prove that the absolute Alexander symmetrization shift $c_0(p/q)$ for `CFT^∂(T)` / `HFT(T)` under rational tangle filling $L = L(r(p/q), T)$ is independent of the rational slope $p/q$ (for a fixed matching class $C$)?

## Executive Summary

**Overall Verdict: `NOT FOUND` for `CFT^∂(T)` / `HFT(T)` across arbitrary rational slopes $p/q$.**

- **Zibrowius (`1712.05050v3`)** explicitly treats all gradings on `CFT^∂(T)` and glued `HFL(L)` as **relative**.
- **Zibrowius (`1909.04267v2`)** proves a unique absolute Alexander grading lift via conjugation symmetry **only for slope $0/1$** and explicitly states that extending this to *arbitrary* slope is *"beyond the scope of this paper"*.
- **Lidman–Moore–Zibrowius (`2006.03521v2`)** works with relative bigradings throughout and uses the covering-space calculus only for Alexander grading *differences*.
- **Petkova–Vértesi (`1410.2161`)** defines an **absolute** Alexander grading that is additive under gluing, **but only for the horizontal-slice/grid-diagram oriented tangle theory `CT^-`**, with a link-component-dependent shift $|L|/2$ in Theorem `\ref{recover_hfk}` (not directly for `CFT^∂(T)` / `HFT(T)` under arbitrary rational filling $r(p/q)$).
- **Ozsváth–Szabó (`math/0512286`)** gives the exact symmetrization formula for closed links in $S^3$, with no Conway-sphere gluing formula.
- **KWZ (`1910.14584v2`, `2105.06308v3`)** and **HRW (`1604.03466`)** do not contain a slope-independence theorem for the `HFT` absolute Alexander grading.

| Paper | arXiv ID | Status for $c_0(p/q)$ slope-independence |
|---|---|---|
| Petkova–Vértesi (2016) | `1410.2161` | **PARTIAL (`FOUND` for `CT^-`, not `HFT`/$r(p/q)$)** |
| Zibrowius (2020) | `1712.05050v3` | **`NOT FOUND`** (explicitly relative) |
| Zibrowius (2019/2020) | `1909.04267v2` | **PARTIAL** (slope `0/1` only; arbitrary slope explicitly open) |
| KWZ (2019) | `1910.14584v2` | **`NOT FOUND`** (Khovanov/BN, not HFT Alexander) |
| LMZ (2020/2022) | `2006.03521v2` | **`NOT FOUND`** (relative bigrading + grading differences) |
| KWZ (2021) | `2105.06308v3` | **`NOT FOUND`** ($\delta$-grading only) |
| Zibrowius (2022) | `2212.08501v2` | **`NOT FOUND`** (relative bigrading; knot-curve shift only) |
| Ozsváth–Szabó (2005/2008) | `math/0512286` | **`FOUND` for closed links only** (no tangle gluing) |
| Ozsváth–Szabó (2003) | `math/0309224` | **`NOT CHECKED`** (e-print archive contained no `.tex` file after `tar -xzf`) |
| HRW (2016) | `1604.03466` | **`NOT FOUND`** (torus boundary; $\mathrm{Spin}^c$ & $\mathbb{Z}/2\mathbb{Z}$ grading) |

> **Note on misremembered IDs:** Queries for `arXiv:2010.00496` and `arXiv:2102.07818` resolve to unrelated papers (condensed matter graphene p-n junctions and LSTM robustness, respectively), not Zibrowius.

---

## Detailed Findings (Verified From Extracted `.tex` Sources)

### 1. Petkova–Vértesi — `arXiv:1410.2161` (*Combinatorial tangle Floer homology*)
- **Status:** **PARTIAL (`FOUND` for `CT^-`, NOT for `CFT^∂(T)` / `HFT(T)` rational filling $r(p/q)$).**
- In `Combinatorial/Combinatorial.tex` (`\subsection{Gradings}\label{ssec:grading}`, lines 683–720):
  > *"Unlike for other bordered theories, one can define surprisingly simple absolute gradings on the structures here. For a shadow $\mathcal{P}$, we define the Maslov and Alexander gradings of a generator $f = (S, T, \phi)$ of the module as*
  > $M(f) = \mathrm{inv}(\phi) - \mathrm{inv}(\phi,\omega) + \mathrm{inv}(\omega)$,
  > $2A(f) = \mathrm{inv}(\phi,\xi^{-1}) - \mathrm{inv}(\phi,\omega) + \mathrm{inv}(\omega) - \mathrm{inv}(\xi^{-1}) - |T_X|$.*"*
- For alternating sequences $\mathbf{P} = (\mathcal{P}_1^\circ, \dots, \mathcal{P}_p^\circ)$, both gradings are strictly additive (`Combinatorial.tex:715-718`):
  $M(\mathbf{f}) = \sum_{j=1}^p M(f_j^\circ)$, $A(\mathbf{f}) = \sum_{j=1}^p A(f_j^\circ)$.
- In `AppsAndHFK/apps.tex` (**Theorem `\ref{recover_hfk}`**, lines 18–22):
  > *"We have a graded homotopy equivalence $\mathit{CT}^-(\mathcal{P}_1^\circ)\boxtimes\cdots\boxtimes\mathit{CT}^-(\mathcal{P}_n^\circ)\simeq g\mathrm{CFK}^-(\mathcal{H})$ that maps a homogeneous generator in Maslov grading $m$ and Alexander grading $a$ to a homogeneous generator in Maslov grading $m + \frac{|L|}{2}$ and Alexander grading $a + \frac{|L|}{2}$."*
- Proof uses **Lemma `\ref{abs_m_lemma}`** and **Equation `\ref{mna}`** ($N' = M' - 2A' - (k-l)$) rather than symmetry (`apps.tex:78, 174-184`).
- **Gap vs. target:** `CT^-` is the oriented horizontal-slice/grid-diagram tangle theory, and the shift $|L|/2$ depends on the number of link components $|L|$. It does not directly prove slope-independence of $c_0(p/q)$ for `CFT^∂(T)` / `HFT(T)` curve pairing under arbitrary rational filling $r(p/q)$.

### 2. Zibrowius — `arXiv:1712.05050v3` (*Peculiar modules for 4-ended tangles*)
- **Status:** **`NOT FOUND`** (explicitly leaves all gradings relative).
- `CFTd.tex:279-289`: Defines $\delta$, $A_{t_k}$, $\overline{A}$, and $h$ as **relative** gradings inherited from `[HDsForTangles, Definition 5.6]`.
- **Remark `\ref{rmk:RelativeGradings}` (`CFTd.tex:420-421`, verbatim):**
  > *"On link Floer homology, one can promote both Alexander and $\delta$-gradings to absolute gradings via symmetries and the spectral sequence to $\widehat{HF}(S^3)$ [OSHFL]. I expect that something similar can be done for our tangle invariants. Alternatively, one could simply fix absolute gradings on a specific test tangle, say a trivial tangle, and then define absolute gradings on all other tangles via the pairing with this test tangle (using Theorem `\ref{thm:CFTdGlueingAsMorphism}`) and the absolute gradings on $\widehat{HFL}$. However, in this paper, we are only working with the relative gradings on $\mathrm{CFT}^\partial$ and $\mathrm{CFT}^-$ inherited from those on $\mathrm{CFT}$ which were defined in [HDsForTangles]. So, throughout this paper, all gradings on $\widehat{CFL}$ should be regarded as relative, too."*
- `Pairing.tex:996`: *"This shows that the Alexander grading on $\mathcal{P}$ is well-defined (as a relative grading). Again, by additivity under glueing, the Alexander grading on both sides of the glueing formula agree."*
- `Applications.tex:82`: Reaffirms that gradings in the skein exact triangle are regarded as relative, citing `Remark~\ref{rmk:RelativeGradings}`.

### 3. Zibrowius — `arXiv:1909.04267v2` (*On symmetries of peculiar modules; or, $\delta$-graded link Floer homology is mutation invariant*)
- **Status:** **PARTIAL (slope $0/1$ ONLY; arbitrary slope explicitly open).**
- **Theorem `\ref{thm:Conjugation:Horizontals}` (`sections/ConjugationBimodule.tex:9-17`, and `Intro.tex:150-156`):** Assuming $\mathrm{HFT}(T)$ contains a component of slope $\frac{0}{1}$, proves there exists a **unique lift** of the Alexander grading on $\mathrm{HFT}(T)$ satisfying bigraded conjugation symmetry for $\mathbf{r}_X(0/1)$, $\mathfrak{i}_n(0/1;2,3)$, and $\mathfrak{i}_n(0/1;4,1)$.
- **`Intro.tex:160` (verbatim):**
  > *"The author expects a similar statement to hold for all slopes. A proof of this would---amongst other things---require a better understanding of the Alexander grading on rational and irrational curves of \emph{arbitrary} slope, which is beyond the scope of this paper."*
- **`sections/ConjugationBimodule.tex:405` (verbatim):**
  > *"Based on such computations, we expect this lemma to be actually true for all curves $\mathbf{r}_X(s)$ and $\mathfrak{i}_n(s;i,j)$ equipped with a suitable absolute bigrading."*
- Only $\delta$-graded conjugation symmetry (`Theorem~\ref{thm:Conjugation:delta}`) is proved for arbitrary slope.

### 4. Kotelskiy–Watson–Zibrowius — `arXiv:1910.14584v2` (`KWZ19`, *Immersed curves in Khovanov homology*)
- **Status:** **`NOT FOUND`** (Khovanov / Bar-Natan multicurves, not `HFT` Alexander gradings).
- `04BNTangleInvariants.tex:86`: Orientation reversal only affects the absolute bigrading of the Bar-Natan invariant.
- `10InfinitelyTwisted.tex:206`: Notes a crossing-count correction term $q^{-(n_+-n_-)}\delta^{-\frac{1}{2}(n_+-n_-)}$ for twisting, and explicitly works with relative bigradings for simplicity.

### 5. Later Zibrowius Papers (2020–2026)
Full `au:Zibrowius` arXiv query (`sortBy=submittedDate&sortOrder=descending&max_results=50`) returned all papers through 2026-06-04. No paper titled *"On the absolute grading of peculiar modules"* or *"Gluing absolute Alexander gradings"* exists on arXiv.
- **`arXiv:2006.03521v2` (Lidman–Moore–Zibrowius, *L-space knots have no essential Conway spheres*, Geom. Topol. 26 (2022)):** **`NOT FOUND`**. Uses relative bigradings throughout (`ReviewHFT.tex:12-24, 109, 200`). Subsection `sec:review:HFT:Alex` develops the covering-space calculus for Alexander grading *differences* between intersection points. `ProofMainThm.tex:34` states that $\widehat{\mathrm{HFK}}(Q_{s_1} \cup T_2)$ is a summand of $\widehat{\mathrm{HFK}}(T_1 \cup T_2)$ *"up to an absolute shift of Maslov and Alexander gradings"*.
- **`arXiv:2105.06308v3` (Kotelskiy–Watson–Zibrowius, *Thin links and Conway spheres*):** **`NOT FOUND`**. `HFTThin.tex:6, 85` explicitly states: *"In this paper we are not concerned with the Alexander grading; our focus is exclusively on the $\delta$-grading."*
- **`arXiv:2212.08501v2` (Zibrowius, *Heegaard Floer multicurves of double tangles*):** **`NOT FOUND`**. `intro.tex:275` states results in relative bigradings; `Remark~\ref{rem:main:absolute_grading}` (`sections/action.tex:137-140`) fixes the absolute grading only on the knot curve segments $\mathbf{c}_k$ for knots $K$ via Alexander symmetry and the $\widehat{\mathrm{HF}}(S^3)$ spectral sequence.
- **`2109.14049v1`, `2202.01460v1`, `2409.05743v2`, `2602.23442v1`:** **`NOT CHECKED`** in full `.tex` (all Khovanov homology / Khovanov multicurves papers, outside HFT Alexander grading scope).

### 6. Ozsváth–Szabó — `arXiv:math/0512286` (*Holomorphic disks and link invariants*)
- **Status:** **`FOUND` for closed links only; `NOT FOUND` for Conway-sphere / tangle gluing.**
- `defhfl.tex:260-285`: Explains that the relative link filtration is defined by $n_{\mathbf{z}}(\phi) - n_{\mathbf{w}}(\phi)$, leaving an overall shift in $H^2(Y, L; \mathbb{Z})$ removed using symmetry (`Section~\ref{sec:Symmetry}`).
- `symmetry.tex`, **Proposition `\ref{prop:JSymmetry}`**: For an oriented $\ell$-component link $\vec{L}$ in $S^3$, writing $c_1(\mathfrak{s}) = \sum_{i=1}^\ell a_i\,\mathrm{PD}[\mu_i]$ and $f(\mathfrak{s}) = \sum_{i=1}^\ell a_i$,
  $$\widehat{\mathrm{HFL}}_d(\vec{L}, \mathfrak{s}) \cong \widehat{\mathrm{HFL}}_{d - f(\mathfrak{s}) + \ell}\!\left(\vec{L},\, J(\mathfrak{s}) + \sum_{i=1}^\ell \mathrm{PD}[\mu_i]\right).$$
- In $\mathbb{H}(L)$ notation (`eq:DefHFLaH`, `eq:SymmetryH`): $c_1(\mathfrak{s}) + \sum_{i=1}^\ell \mathrm{PD}[\mu_i] = 2\,\mathrm{PD}[h]$ gives $\widehat{\mathrm{HFL}}_d(\vec{L}, h) = \widehat{\mathrm{HFL}}_{d - |h|}(\vec{L}, -h)$.
- No Conway-sphere gluing or rational-slope shift theorem.
- `arXiv:math/0309224` (knot invariants): **`NOT CHECKED`** (downloaded archive did not yield `.tex` files via `tar -xzf`).

### 7. Hanselman–Rasmussen–Watson — `arXiv:1604.03466` (*Bordered Floer homology for manifolds with torus boundary via immersed curves*)
- **Status:** **`NOT FOUND`** for absolute Alexander grading gluing across slopes.
- `INTRODUCTION.tex:134`: Notes refined invariant tracking $\mathrm{Spin}^c$ structures and the absolute $\mathbb{Z}/2\mathbb{Z}$ grading.
- `MANIFOLDS.tex:552`: Identifies $HF(\widehat{\mathrm{HF}}(M, \mathfrak{s}_0), \mu_i) = \widehat{\mathrm{HFK}}(K_\mu, i)$ for a fixed meridian $\mu$. No statement that an Alexander symmetrization shift is independent of filling slope.
