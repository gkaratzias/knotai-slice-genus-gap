# Primary-Source Audit: Zibrowius `arXiv:1909.04267v2`

**Workspace:** `c:\github\paper\knotai-slice-genus-gap\v9_deep_structure\proof_attack_final4\sub2_arxiv_1909_04267_audit\` (no files outside this directory were modified).
**Primary source fetched:** `https://arxiv.org/e-print/1909.04267` (`HTTP 200`, `621,128` bytes, extracted to `src/`).
**Version metadata (`https://arxiv.org/abs/1909.04267`):** `arXiv:1909.04267v2` [math.GT] (v1: 10 Sep 2019; v2: 12 Nov 2019), published in *J. Eur. Math. Soc.* **25.8** (2023), 2949–3006.
**Title:** *"On symmetries of peculiar modules; or, $\delta$-graded link Floer homology is mutation invariant"* — Claudius Bodo Zibrowius.

---

## Executive Verdict

1. **The Big Question — Does `arXiv:1909.04267v2` establish an *absolute* Alexander grading on $\mathrm{HFT}(T)$ and/or prove that the gluing shift $c_0(p/q)$ in Theorem 1.13 is independent of $p/q$?**
   - **NO (NOT IN `arXiv:1909.04267v2`).** Throughout `arXiv:1909.04267v2`, $\mathrm{CFT}^\partial(T)$ and $\mathrm{HFT}(T)$ are treated exclusively as **relatively bigraded** invariants. Neither **Theorem 1.6** nor **Theorem 1.13** (the Glueing Theorem) states or proves preservation of an *absolute* Alexander grading or a $(p/q)$-independent gluing shift $c_0(p/q)$.
   - Consequently, **`arXiv:1909.04267v2` alone does NOT supply Assumption (2) of Track 2's 3-line derivative-jump proof** of cross-slope lift compatibility $L_{s_1} = L_{s_2}$.
   - Theorem 1.13 cites **`\cite[Theorem~5.9]{PQMod}`** (`arXiv:1712.05050`, *J. Topol.* 13(1):77–158, 2020), and Theorem 1.6 cites `\cite[Theorem~0.1 and Corollary~0.7]{PQMod}`. Whether `[PQMod]` itself defines a canonical absolute Alexander grading (or proves $(p/q)$-independence of $c_0(p/q)$) was **not** audited here and remains **OPEN**.

2. **Theorem Numbering Warning Resolved:**
   - **Theorem 1.13 IS the Glueing Theorem for $\mathrm{HFT}$ in `arXiv:1909.04267v2`** (`\label{thm:GlueingTheorem:HFT}`, citing `[PQMod, Theorem 5.9]`). (This is distinct from `KWZ19`, `arXiv:1910.14584`, which is cited in `HFTSymmetries.bbl`.)

3. **Exact Remark on Arbitrary Slopes / Cross-Slope Lift Compatibility:**
   - Immediately after **Theorem 0.9** (`Intro.tex:160`), Zibrowius explicitly states that extending bigraded conjugation symmetry to arbitrary slopes is **beyond the scope of the paper** because it requires *"a better understanding of the Alexander grading on rational and irrational curves of arbitrary slope"*.

---

## 1. PROVEN / VERIFIED VERBATIM FROM PRIMARY SOURCE (`arXiv:1909.04267v2`)

### 1.1. Exact Section Structure (`HFTSymmetries.tex` uses `\setcounter{section}{-1}`)

- **Section 0:** `sections/Intro.tex` — *Introduction* (`\label{sec:Intro}`)
- **Section 1:** `sections/Background.tex` — *Review: peculiar modules* (`\label{sec:background}`)
- **Section 2:** `sections/MCG.tex` — *The action of the mapping class group* (`\label{sec:ActionMCG}`)
- **Section 3:** `sections/Linearity.tex` — *Linearity* (`\label{sec:Linearity}`)
- **Section 4:** `sections/Stabilization.tex` — *Stabilization* (`\label{sec:Stabilization}`)
- **Section 5:** `sections/HalfIdentityBimodule.tex` — *The action of the half-identity bimodule* (`\label{sec:HalfId}`)
- **Section 6:** `sections/ConjugationBimodule.tex` — *Conjugation* (`\label{sec:ConjugationBimodule}`)

### 1.2. Exact Theorem Numbers & Verbatim Statements

*(Note: all theorems share the single counter `theorem` within each section, per `\newtheorem{theorem}{Theorem}[section]` in `HFTSymmetries.tex:75`.)*

- **Theorem 0.2** (`Intro.tex:50-52`, referencing `\ref{thm:MCGaction}`):
  > $\HFT$ commutes with the action of the mapping class group of $\FourPuncturedSphere$.

- **Theorem 0.5** (`Intro.tex:97-99`, referencing `\ref{thm:linearCurves}, \ref{thm:rigid_curves}`):
  > For a 4-ended tangle $T$ in a $\mathbb{Z}$-homology 3-ball, the underlying curve of each component of $\HFT(T)$ is either rational or irrational. Moreover, if it is irrational, its local system is equal to an identity matrix.

- **Theorem 0.6** (`Intro.tex:112-116`, `\label{thm:intro:stabilization}`, referencing `\ref{thm:stabilization}`):
  > $\HFT$ commutes with stabilization. More explicitly, for any stabilized tangle $T(n_1,\dots,n_{|T|})$,
  > $$\HFT(T(n_1,\dots,n_{|T|}))=\bigotimes_{k=1}^{|T|} V_{t_k}^{\otimes n_k}\otimes\HFT(T),$$
  > where $V_t$ is a 2-dimensional vector space supported in a single relative $\delta$-grading and two consecutive relative Alexander gradings $t^{+1}$ and $t^{-1}$.

- **Theorem 0.9** (`Intro.tex:150-159`, `\label{thm:Conjugation:Horizontals:INTRO}`, referencing `\ref{thm:Conjugation:Horizontals}`):
  > **[Bigraded conjugation symmetry for horizontal components; \ref{thm:Conjugation:Horizontals}]**
  > Given an oriented 4-ended tangle $T$, let us fix an absolute lift of the $\delta$-grading of $\HFT(T)$. Suppose, $\HFT(T)$ contains a component of slope $\tfrac{0}{1}$. Then, there exists a unique lift of the Alexander grading on $\HFT(T)$ such that for all local systems $X$ and positive integers $n$,
  > $$\rr\Big(\Rat_X(\slopeZero)(T)\Big)= \Rat_{X^{-1}}(\slopeZero)(T)$$
  > and:
  > $$\rr\Big(\Irr_n(\slopeZero;2,3)(T)\Big)=\Irr_n(\slopeZero;4,1)(T)$$
  > if the tangle ends $\texttt{2}$ and $\texttt{3}$ belong to different open tangle components and
  > $$\rr\Big(\Irr_n(\slopeZero;2,3)(T)\Big)\cdot(t_{2,3}+t_{2,3}^{-1})= \Irr_n(\slopeZero;4,1)(T)\cdot(t_{4,1}+t_{4,1}^{-1})$$
  > otherwise, where $t_{2,3}$ and $t_{4,1}$ are the colours of the tangle components at the tangle ends ($\texttt{2}$ and $\texttt{3}$) and ($\texttt{4}$ and $\texttt{1}$), respectively.

- **Theorem 6.1** (full version of Theorem 0.9, `ConjugationBimodule.tex:9-17`, `\label{thm:Conjugation:Horizontals}`):
  > Given an oriented 4-ended tangle $T$, let us fix an absolute lift of the $\delta$-grading of $\HFT(T)$. For $n>0$ and any local system $X$, fix the Alexander grading on $\mathfrak{b}_n\coloneqq \mathfrak{i}_n(\frac{0}{1};2,3)$, $\mathfrak{d}_n\coloneqq \mathfrak{i}_n(\frac{0}{1};4,1)$ and $\Rat_X\coloneqq \Rat_X(\frac{0}{1})$ as in Figure~\ref{fig:ConjugationBimodule:ImmersedCurve}, where $m=\dim X$. Let us assume that $\HFT(T)$ contains a component of slope $\slopeZero$. Then there exists a unique lift of the Alexander grading on $\HFT(T)$, independent of $n$ and $X$, such that
  > $$\rr\Big(\Rat_X(T)\Big)= \Rat_{X^{-1}}(T)$$
  > and:
  > $$\rr\Big(\mathfrak{b}_n(T)\Big) = \mathfrak{d}_n(T)$$
  > if the tangle ends $\texttt{2}$ and $\texttt{3}$ belong to different open tangle components and
  > $$\rr\Big(\mathfrak{b}_n(T)\Big)\cdot(t_b+t_b^{-1})= \mathfrak{d}_n(T)\cdot(t_d+t_d^{-1})$$
  > otherwise, where $t_b$ and $t_d$ are the colours of the tangle components at those tangle ends adjacent to the sites $b$ and $d$, respectively.

- **Theorem 1.6** (`Background.tex:122-135`, `\label{thm:PecMod}`, citing `\cite[Theorem~0.1 and Corollary~0.7]{PQMod}`):
  > For any oriented 4-ended tangle $T$ in a $\mathbb{Z}$-homology 3-ball, one can define a peculiar module $\CFTd(T)\in\ob(\pqMod_{P_T})$, where $P_T$ is the ordered matching induced by $T$. Furthermore, its bigraded chain homotopy type is an invariant of the tangle. Moreover, let $L=L(T_1,T_2)$ be the result of glueing two oriented 4-ended tangles $T_1$ and $T_2$ together such that their orientations match. Also, let $V_t$ be as in Theorem~\ref{thm:intro:stabilization} and let $\mr(T_1)$ be the mirror image of $T_1$ with the orientation of all components reversed. Then
  > $$\HFL(L)\otimes V_t \cong \Homology\left(\Mor\left(\CFTd(\mr(T_1)),\CFTd(T_2)\right)\right)$$
  > if the four open components of the tangles become identified to the same component of colour $t$ and
  > $$\HFL(L) \cong \Homology\left(\Mor\left(\CFTd(\mr(T_1)),\CFTd(T_2)\right)\right)$$
  > otherwise.

- **Theorem 1.13** (`Background.tex:205-220`, `\label{thm:GlueingTheorem:HFT}`, citing `\cite[Theorem~5.9]{PQMod}`):
  > With the same notation as in Theorems~\ref{thm:PecMod} and~\ref{thm:classificationPecMod},
  > $$\HFL(L)\otimes V_t \cong \LagrangianFH\left(\HFT(\mr(T_1)),\HFT(T_2)\right)$$
  > if the four open components of the tangles become identified to the same component of colour $t$ and
  > $$\HFL(L) \cong \LagrangianFH\left(\HFT(\mr(T_1)),\HFT(T_2)\right)$$
  > otherwise.

### 1.3. Verbatim Remarks on Relative vs. Absolute Alexander Grading

- `Intro.tex:37`:
  > *"The invariant $T\mapsto\CFTd(T)$ associates with any oriented 4-ended tangle $T$ in a $\mathbb{Z}$-homology 3-ball $M$ the homotopy class of a **relatively bigraded** curved type D structure $\CFTd(T)$ over an algebra $\Ad$."*

- `Intro.tex:131`:
  > *"Like link Floer homology, peculiar modules come with a **relative bigrading**. More precisely, if $T$ is an oriented 4-ended tangle in a $\mathbb{Z}$-homology 3-ball, the generators $\CFTd(T)$ carry a homological grading $h$ which is a **relative $\mathbb{Z}$-grading** as well as a multivariate Alexander grading $A$, which is a **relative $\mathbb{Z}^{|T|}$-grading**, where $|T|$ is the number of components of $T$."*

- `Background.tex:95`:
  > *"More explicitly, an object of this category is a pair $(C,\partial)$, where $C$ is a **relatively $\delta$-graded (and Alexander graded)** right $\Id$-module..."*

- `ConjugationBimodule.tex:702` (opening line of the proof of Theorem 6.1):
  > *"Let us fix an absolute lift of the bigrading of $\HFT(T)$."*
  *(And lines 783: "So if we shift the Alexander grading of $\HFT(T)$ by $t^{\frac{1}{2}A}$, we obtain the absolute lift of the Alexander grading with the desired properties." — proving that in Theorem 6.1 the lift is obtained purely by shifting an arbitrary initial lift of the **relative** Alexander grading of $\HFT(T)$.)*

- `MCG.tex:515`:
  > *"Finally, the graded statement follows from the additivity of gradings as in the proof of the Glueing Theorem for $\CFTd$, together with the fact that the meridional suture around the tangle end $\texttt{3}$ of $T$ becomes the meridional suture around the tangle end $\texttt{4}$ of $\tau T$ and vice versa."*

### 1.4. Verbatim Text Immediately After Theorem 0.9, Arbitrary Slopes, Odd/Even, and Mutation of $\mathfrak{i}_n$

- **Immediately after Theorem 0.9 (`Intro.tex:160`):**
  > *"The author expects a similar statement to hold for all slopes. A proof of this would---amongst other things---require a better understanding of the Alexander grading on rational and irrational curves of \emph{arbitrary} slope, which is beyond the scope of this paper. However, if we content ourselves with the $\delta$-grading, we can easily deduce the following result:"*

- **Remark after Lemma 6.4 (`ConjugationBimodule.tex:404-406`, `\label{lem:ConjBimod:ActionOnHorizontalComponents}`):**
  > *"The proof of this lemma is perhaps the most technical one in this paper. The action of the bimodule $\ConjBimod$ on any given curve can also be computed using the Mathematica notebook~\cite{ConjugationAction.nb} and the author's Mathematica package~\cite{PQM.m}. Based on such computations, we expect this lemma to be actually true for all curves $\Rat_X(\slope)$ and $\mathfrak{i}_n(\slope;i,j)$ equipped with a suitable absolute bigrading."*

- **Odd vs. even mentions in `arXiv:1909.04267v2`:**
  - Zero occurrences of "odd vs. even Alexander shift" anywhere in `src/sections/*.tex`.
  - The **only** odd/even distinction concerning $\mathfrak{i}_n$ curves is in Section 3 (`Linearity.tex:419, 488`), where Zibrowius distinguishes whether the number of horizontal curve segments starting at the generator $a$ adjacent to $b$ is odd or even (to force local system $X\cdot X^{-1} = \mathrm{id}$ in the odd case and derive a contradiction in the even case).

- **Mutation of $\mathfrak{i}_n$ curves (`ConjugationBimodule.tex:869-875`, proof of Theorem 0.11 / `thm:MutInvHFT`):**
  > *"The slopes of the components of $\HFT$ are preserved under any mutation. This can be seen by observing that mutation preserves rational tangles and hence also the rational curves $\Rat(\slope)$ for all slopes $\slope\in\QPI$. The rational curve $\Rat(\slope)$ separates the irrational curves $\Irr_n(\slope;i_1,i_2)$ and $\Irr_n(\slope;i_3,i_4)$. So mutation either preserves an irrational curve $\Irr_n(\slope;i_1,i_2)$ or it sends it to its counterpart $\Irr_n(\slope;i_3,i_4)$. Now, by Theorem~\ref{thm:Conjugation:delta}, the number of irrational curves and their counterparts is the same in each $\delta$-grading. Also, the local systems of rational curves are either preserved or inverted, but again, by Theorem~\ref{thm:Conjugation:delta}, the number of each of these is the same in each grading. So $\HFTdelta(T)$ is preserved by mutation."*

---

## 2. OPEN / NOT IN `arXiv:1909.04267v2`

1. **Canonical absolute Alexander grading on $\mathrm{HFT}(T)$ & $(p/q)$-independence of $c_0(p/q)$:**
   - Not stated or proved anywhere in `arXiv:1909.04267v2`.
   - To check whether the *underlying* Glueing Theorem (`[PQMod, Theorem 5.9]`, `arXiv:1712.05050`) establishes an absolute Alexander grading formula with $(p/q)$-independent shift $c_0$ (for fixed matching class $C$), one must inspect the primary source of **`arXiv:1712.05050`**.
2. **Cross-slope lift compatibility ($L_{s_1} = L_{s_2}$):**
   - Explicitly outside the scope of `arXiv:1909.04267v2` (see verbatim quote from `Intro.tex:160` above).
   - Note also: in `arXiv:1909.04267v2`, **no** claim is made about odd vs. even Alexander shifts under mutation of $\mathfrak{i}_n$ curves.
3. **Note on theorem count discrepancy:**
   - `Intro.tex` states Theorems 0.1–0.11; we extracted exact statements for all requested theorems (`0.2`, `0.5`, `0.6`, `0.9`, `1.13`, plus `1.6` and `6.1`). Note that the LaTeX source (`e-print/1909.04267`) was inspected directly rather than the compiled PDF page breaks, so "page 6" corresponds to the location immediately following Theorem 0.9 in Section 0 (`Intro.tex:160`).
