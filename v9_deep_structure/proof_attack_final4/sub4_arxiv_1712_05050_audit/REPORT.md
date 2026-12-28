# Audit of `arXiv:1712.05050v3` (`[PQMod]`) for Absolute Alexander Grading & Cross-Slope Shift Independence

**Source audited:** Claudius Zibrowius, *"Peculiar modules for 4-ended tangles"*, `arXiv:1712.05050v3` `[math.GT]` (submitted 13 Dec 2017; last revised 8 Jul 2019; accepted by *J. Topol.*, DOI `10.1112/topo.12120`, published *J. Topol.* 13(1):77–158, 2020).  
**Primary LaTeX source extracted to:** `$env:TEMP\pqmod_audit\src\` (outside the git repo; no tarballs or PDFs added to the repository).

---

## Executive Verdict

**NO.** `arXiv:1712.05050v3` does **NOT** define a canonical **absolute** Alexander grading (or $\delta$-grading) on $\CFTd(T)$ or $\HFT(T)$, and does **NOT** prove that the gluing shift $c_0(p/q)$ between the relative grading on $\LagrangianFH(L_{\mr(T_1)}, L_{T_2})$ and the absolute/symmetrized Alexander grading on $\HFL(L(T_1, T_2))$ is independent of the slope $p/q$.

On the contrary, Zibrowius **explicitly states** in **Remark `\ref{rmk:RelativeGradings}`** (`CFTd.tex:420–422`) that **all gradings throughout the entire paper—including on $\CFTd$, $\CFTminus$, and $\CFL$—are relative only**, and merely remarks that promoting them to absolute gradings is something he *expects* can be done.

Therefore, **`arXiv:1712.05050` Theorem 5.9 (`\ref{thm:CFTdGlueingAsMorphism}`) does NOT by itself justify Assumption (2) (cross-slope lift compatibility $L_{s_1} = L_{s_2}$, i.e., independence of $c_0(p/q)$ from the slope $p/q$)** in any proof that requires absolute/symmetrized Alexander gradings on $\HFL(L(R_{p/q}, T))$.

---

## 1. `PROVEN / VERIFIED VERBATIM` (Exact Quotes & File/Line References)

### 1.1 Explicit Disclaimer: All Gradings Are Relative Only
**`sections/CFTd.tex:420–422` (`\label{rmk:RelativeGradings}`):**
> `\begin{remark}\label{rmk:RelativeGradings}`  
> `On link Floer homology, one can promote both Alexander and $\delta$-gradings to absolute gradings via symmetries and the spectral sequence to $\HF(S^3)$~\cite{OSHFL}. I expect that something similar can be done for our tangle invariants. Alternatively, one could simply fix absolute gradings on a specific test tangle, say a trivial tangle, and then define absolute gradings on all other tangles via the pairing with this test tangle (using Theorem~\ref{thm:CFTdGlueingAsMorphism}) and the absolute gradings on $\HFL$. However, in this paper, we are only working with the relative gradings on $\CFTd$ and $\CFTminus$ inherited from those on $\CFT$ which were defined in~\cite{HDsForTangles}. So, throughout this paper, all gradings on $\CFL$ should be regarded as relative, too.`  
> `\end{remark}`

This disclaimer is explicitly reiterated in:
- **`sections/Applications.tex:82`:**
  > `However, we remind the reader that all gradings on link Floer homology should be regarded as relative, see Remark~\ref{rmk:RelativeGradings}, so the graded version of the following theorem is not quite as strong as Ozsv\'{a}th and Szab\'{o}'s result in the case $n=1$.`
- **`sections/PeculiarModulesAsCurves.tex:914`:**
  > `However, since I expect that the relative $\delta$-gradings of generators of peculiar modules can be lifted to absolute ones agreeing with those of the corresponding Kauffman states, I am using the $\delta$-grading from~\cite[Example~6.9]{HDsForTangles} here.`
- **`sections/CFTd.tex:1269`:**
  > `In \cite[Theorem~1.3]{OSHFKalt} and \cite[Theorem~1.3]{OSHFL}, Ozsv\'{a}th and Szab\'{o} showed that the link Floer homology $\HFL$ of alternating links is completely determined by the Alexander polynomial (and, to be precise, the signature, but this is only needed to fix the absolute homological and $\delta$-grading).`

### 1.2 Exact Statements of Theorem 0.1 and Corollary 0.7
- **Theorem 0.1 (`sections/Intro.tex:15–17`, `\label{thm:INTROPecMod}`, citing `\ref{thm:PecMod}`):**
  > `Given a 4-ended oriented tangle \(T\) in a homology 3-ball with spherical boundary, the bigraded chain homotopy types of \(\CFTminus(T)\) and \(\CFTd(T)\) are invariants of~\(T\).`
- **Corresponding body statement, Theorem `\ref{thm:PecMod}` (`sections/CFTd.tex:416–418`):**
  > `\(\CFTminus(T)\) is indeed a well-defined generalised peculiar module. Furthermore, its relatively bigraded chain homotopy type is an invariant of the tangle~\(T\). Hence \(\CFTd(T)\) is a well-defined peculiar module, whose relatively bigraded chain homotopy type is also an invariant of the tangle~\(T\).`
- **Corollary 0.7 (`sections/Intro.tex:184–188`, `\label{cor:INTROCFTdGlueingAsMorphism}`, citing `\ref{thm:CFTdGlueingAsMorphism}`):**
  > `With the same notation as in Theorems~\ref{thm:INTROCFTdGeneralGlueing} and~\ref{thm:classificationPecMod},`  
  > `$$\HFL(L)\otimes V^{i}\cong H_\ast(\Mor(\CFTd(\mr(T_1)),\CFTd(T_2)))\cong\LagrangianFH(L_{\mr(T_1)},L_{T_2}),$$`  
  > `where \(\mr(T_1)\) denotes the reversed mirror of \(T_1\) (see Definition~\ref{def:reversedmirror}).`

### 1.3 Definition of Relative Alexander Grading on $\CFTd(T)$ and $L_T$
- **`sections/CFTd.tex:225–238` (`\label{def:RecallGradingsFromHDsForTangles}`):**
  > `Furthermore, for every component $t$ of the tangle, there is a relative $\mathbb{Z}$-grading $A_t$, which is called the \textbf{Alexander grading}, see \cite[Definition~5.6]{HDsForTangles}. Given an ordered matching $P=\{\{i_1,o_1\},\{i_2,o_2\}\}$, we define $A_{t_k}$ for $k=1,2$ by`  
  > `\[A_{t_k}(\y)-A_{t_k}(\x):=A_{t_k}(\phi):=p_{o_k}(\phi)+q_{o_k}(\phi)-p_{i_k}(\phi)-q_{i_k}(\phi).\]`  
  > `For $j=1,\dots,n$, we define $A_{t'_j}$ by`  
  > `\[A_{t'_j}(\y)-A_{t'_j}(\x):=A_{t'_j}(\phi):=2w_j(\phi)-2z_j(\phi).\]`
- **`sections/PeculiarModulesAsCurves.tex:8` (`\label{def:ImmersedCurveInvariantspqMod}`):**
  > `If the tangle $T$ is oriented, the Alexander gradings on $\CFTd(T)$ give rise to an Alexander grading on $L_T$, which is defined similar to the $\delta$-grading. More precisely, the \textbf{Alexander grading of a curve} is an Alexander grading $A$ of intersection points of the curve with the four arcs parametrizing the 4-punctured sphere, such that if $x$ and $y$ are joined by a curve segment corresponding to an algebra element $p^s_t\in\Ad$ from $x$ to $y$, $A(y)-A(x)+A(p^s_t)=0$. The Alexander grading on the Lagrangian intersection Floer homology of two bigraded curves is defined in exactly the same way as the $\delta$-grading, namely via the Alexander grading of resolutions of intersection points, see Definitions~\ref{def:resolution} and~\ref{def:gradingVIAresolution}.`

*(Note: Definition `\ref{def:gradingVIAresolution}` in `Classification.tex:1811–1813` defines the $\delta$-grading of an intersection point to be the $\delta$-grading of its resolution $\varphi(x)$, and the Alexander grading is defined analogously—purely from the relative gradings of the dots on the two curves and the grading of the algebra element $p^s_{s'}$.)*

### 1.4 Exact Statement and Proof of Theorem 5.9 (Glueing Theorem, version 2)
Numbering check in `sections/PeculiarModulesAsCurves.tex`:
`5.1` Definition (`def:ImmersedCurveInvariantspqMod`), `5.2` Theorem (`thm:ImmersedCurveInvariants`), `5.3` Definition, `5.4` Proposition, `5.5` Definition, `5.6` Theorem, `5.7` Corollary (`cor:PeculiarModulesFromNiceDiagrams`), `5.8` Remark, **`5.9` Theorem (`thm:CFTdGlueingAsMorphism`)**.

**`sections/PeculiarModulesAsCurves.tex:245–269` (`\label{thm:CFTdGlueingAsMorphism}`):**
> `\begin{theorem}[(Glueing Theorem, version 2)]\label{thm:CFTdGlueingAsMorphism}`  
> `With the same notation as in Theorem~\ref{thm:CFTdGeneralGlueing},`  
> `\[\HFL(L)\otimes V^{i}\cong\LagrangianFH(L_{\mr(T_1)},L_{T_2})\cong H_\ast(\Mor(\CFTd(\mr(T_1)),\CFTd(T_2))),\]`  
> `where \(\mr(T_1)\) denotes the reversed mirror of \(T_1\) (see Definition~\ref{def:reversedmirror}).`  
> `\end{theorem}`

Exact grading argument in its proof (`PeculiarModulesAsCurves.tex:258–263`):
> `Let $\bullet(\textcolor{red}{s},i)$ be a generator of $\Pi(L_{\rr(T_1)})$ and $\bullet(\textcolor{blue}{s'},i')$ a generator of $\Pi(L_{T_2})$, where $\textcolor{red}{s}\in\{\textcolor{red}{a},\textcolor{red}{b},\textcolor{red}{c},\textcolor{red}{d}\}$ and $\textcolor{blue}{s'}\in\{\textcolor{blue}{a},\textcolor{blue}{b},\textcolor{blue}{c},\textcolor{blue}{d}\}$, such that there exists a generator $\textcolor{red}{s}\textcolor{blue}{s'}\in\mathcal{P}$. Then the $\delta$-grading of the corresponding intersection point agrees with the $\delta$-grading of $\bullet(\textcolor{red}{s},i)\boxtimes\mathcal{P}\boxtimes\bullet(\textcolor{blue}{s'},i')$; namely, it is equal to`  
> `$$ \delta(\bullet(\textcolor{blue}{s'},i'))+\delta(\bullet(\textcolor{red}{s},i))+\delta(\textcolor{red}{s}\textcolor{blue}{s'})= \delta(\bullet(\textcolor{blue}{s'},i'))-\delta(\m(\bullet(\textcolor{red}{s},i)))+\delta(\textcolor{red}{s}\textcolor{blue}{s'}), $$`  
> `which can be checked for each generator $\textcolor{red}{s}\textcolor{blue}{s'}\in\mathcal{P}$ separately. A similar argument also shows that the Alexander gradings agree on both sides.`

### 1.5 Exact Relative Grading in Theorem `\ref{thm:CFTdGeneralGlueing}` (Glueing Theorem, version 1)
**`sections/Pairing.tex:228–233` (`\label{thm:CFTdGeneralGlueing}`):**
> `\begin{theorem}[(Glueing Theorem, version 1)]\label{thm:CFTdGeneralGlueing}`  
> `Let \(T_1\) and \(T_2\) be two 4-ended tangles and \(L=L(T_1,T_2)\). Let \(\mathcal{P}\) be the strictly unital left-left type~AA structure over \((\Ad,\Ad)\) defined in Figure~\ref{fig:GlueingTypeAAstructure}, where the Alexander grading of \(\Ad\) is given by the ordered matching for \(T_2\). Then`  
> `\[\CFL(L)\otimes V^{i}\cong\CFTd(\rr(T_1))\boxtimes\,\mathcal{P}\boxtimes\,\CFTd(T_2)\]`  
> `where \(V\) is the 2-dimensional vector space supported in Alexander gradings \(t\) and~\(t^{-1}\) and identical \(\delta\)-gradings and where \(i=\vert T_1\vert+\vert T_2\vert-\vert L\vert-2\in\{0,1\}\).`  
> `\end{theorem}`

Exact grading argument in its proof (`sections/Pairing.tex:995–996`):
> `Finally, the $\delta$-grading on $\mathcal{P}$ is calculated as usual, see~\cite[Definition~5.13]{HDsForTangles}. By the additivity of the $\delta$-grading under glueing, the $\delta$-gradings on both sides of our glueing formula agree.`  
> `Similarly, if $A$ is the Alexander grading induced by an ordered matching for $T_2$, then the three generating periodic domains have vanishing Alexander gradings. This shows that the Alexander grading on $\mathcal{P}$ is well-defined (as a relative grading). Again, by additivity under glueing, the Alexander grading on both sides of the glueing formula agree.`

And the relative Alexander gradings of the 8 generators of $\mathcal{P}$ (`sections/Pairing.tex:255–305`, Figure `\ref{fig:GlueingTypeAAstructure}`) are:
- $\textcolor{red}{a}\textcolor{blue}{a},\ \textcolor{red}{b}\textcolor{blue}{b},\ \textcolor{red}{c}\textcolor{blue}{c},\ \textcolor{red}{d}\textcolor{blue}{d}$: $t^{(0,0)}$
- $\textcolor{red}{a}\textcolor{blue}{b}$: $t^{A(q_2)}$, $\quad \textcolor{red}{b}\textcolor{blue}{a}$: $t^{A(p_2)}$
- $\textcolor{red}{d}\textcolor{blue}{c}$: $t^{-A(q_4)}$, $\quad \textcolor{red}{c}\textcolor{blue}{d}$: $t^{-A(p_4)}$

where $t^{(a_1, a_2)} = t_1^{a_1}t_2^{a_2}$ if $i=0$ and $t^{a_1+a_2}$ if $i=1$ (`Pairing.tex:238–244`). Note that the relative Alexander grading on $\mathcal{P}$ depends **only on the ordered matching for $T_2$** (not on the interior topology of $T_1$ or $T_2$).

---

## 2. `OPEN / NOT IN arXiv:1712.05050`

The following statements are **absent** from `arXiv:1712.05050v3`:

1. **No canonical absolute Alexander grading on $\CFTd(T)$ or $\HFT(T)$:** There is no theorem constructing an absolute Alexander grading lift on $\CFTd(T)$ via symmetry ($A \mapsto -A$), Euler characteristic / Alexander polynomial symmetrization, or Kauffman states.
2. **No proof of absolute additivity on gluing:** Because all gradings on $\CFTd(T_1)$, $\CFTd(T_2)$, $\mathcal{P}$, and $\CFL(L)$ are explicitly treated as *relative* gradings, `arXiv:1712.05050v3` proves only that relative grading *differences* are preserved additively under gluing (`Pairing.tex:995–996`, `PeculiarModulesAsCurves.tex:258–263`). It contains **no** theorem relating the constant overall shift to the absolute (symmetrized) Alexander grading on $\HFL(L)$.
3. **No proof that $c_0(p/q)$ is independent of slope $p/q$:** Even for a fixed tangle $T_2$ and a family of rational tangles $T_1 = R_{p/q}$ with fixed matching class, `arXiv:1712.05050v3` does not prove that the overall shift between the relative grading on $\LagrangianFH(L_{\mr(R_{p/q})}, L_{T_2})$ and the symmetrized Alexander grading on $\HFL(L(R_{p/q}, T_2))$ is independent of $p/q$.
4. **No statement of what the pairing shift equals for `mr(R_{p/q})`:** The fact that the *relative* grading formula is $A_{\rr(T_1)} + A_{\mathcal{P}} + A_{T_2}$ (with $A_{\mathcal{P}}$ depending only on the ordered matching of $T_2$) is **consistent with** slope-independence of $c_0(p/q)$ once an absolute/symmetrized lift is established on $\CFTd(T_1)$ and $\CFTd(T_2)$ separately—but `arXiv:1712.05050v3` does **not** prove that absolute lift or its additivity under gluing.

---

## 3. Exact Missing Statement Needed to Justify Cross-Slope Lift Compatibility

To close Assumption (2) ($L_{s_1} = L_{s_2}$, i.e., $c_0(p/q)$ independent of $p/q$) rigorously, one needs an **external result beyond `arXiv:1712.05050v3`** (or an independent proof) establishing:

> **Missing Proposition:** There is a canonical absolute (symmetrized) Alexander grading lift $\widetilde{A}$ on $\CFTd(T)$ (and $\HFT(T)$) for every oriented 4-ended tangle $T$ such that for any two oriented tangles $T_1, T_2$ glued to a link $L = L(T_1, T_2)$, the isomorphism of Theorem 5.9 (`\ref{thm:CFTdGlueingAsMorphism}`)
> $$\HFL(L) \otimes V^i \cong \LagrangianFH(L_{\mr(T_1)}, L_{T_2}) \cong H_\ast(\Mor(\CFTd(\mr(T_1)), \CFTd(T_2)))$$
> preserves the **absolute (symmetrized)** Alexander grading—equivalently, the overall shift relating $\widetilde{A}_{\rr(T_1)} + A_{\mathcal{P}} + \widetilde{A}_{T_2}$ to the symmetrized Alexander grading $A_{\mathrm{sym}}$ on $\HFL(L)$ is zero (or a constant depending at most on the ordered matching, not on the specific tangles $T_1, T_2$ or the slope $p/q$).

*(In `arXiv:1712.05050v3`, the additivity formula itself already has no $p/q$-dependent term at the **relative** level—the only gap in `[PQMod]` is that it never promotes the relative gradings on $\CFTd$ and $\CFL$ to absolute/symmetrized ones and never proves that the absolute symmetrization on $\HFL(L)$ coincides with the sum of the absolute symmetrizations on $\CFTd(\rr(T_1))$, $\mathcal{P}$, and $\CFTd(T_2)$.)*
