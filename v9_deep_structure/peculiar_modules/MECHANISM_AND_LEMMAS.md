# Peculiar-Module Mechanism and Missing Lemmas for $(t+1)^4 \mid D(t)$

This note documents the exact algebraic and Heegaard Floer mechanism identified for the factor
$$(t - 2 + t^{-1})(t + 2 + t^{-1})^2 = t^{-3}(t - 1)^2(t + 1)^4$$
observed across Conway mutant pairs (see `../proof_blueprint.md`). Every statement is explicitly tagged as **PROVEN**, **VERIFIED COMPUTATIONALLY (FINITE CHECK)**, or **OPEN / NOT YET PROVEN**.

No files in `v1`–`v8` were modified; all scripts in this folder are exact copies of the scratch scripts that exited `0`.

---

## 1. Conventions

- Standard knot Floer variables: $P_K(t, d) = \sum_{A, \delta} \operatorname{rk}\widehat{\mathrm{HFK}}_{A+\delta}(K, A)\, t^A d^\delta$, where $\delta = M - A \in \mathbb{Z}$ and $A \in \mathbb{Z}$.
- Zibrowius peculiar-module variables (arXiv:1909.04267, *J. Eur. Math. Soc.* 25.8 (2023), 2949–3006): the reduced Alexander grading is $\overline{A} = 2A$, with $h = \frac{1}{2}\overline{A} - \delta$. We write $u := t_{\mathrm{Zib}} = t^{1/2}$, so the stabilization vector space $V_t$ (Theorem 0.6 of arXiv:1909.04267) has Poincaré polynomial
  $$V_t = u + u^{-1} = t^{1/2} + t^{-1/2}, \qquad V_t^2 = u^2 + 2 + u^{-2} = t + 2 + t^{-1} = t^{-1}(t + 1)^2.$$
- In the scripts `peculiar_pairing.py`, `compute_mor.py`, `compute_pairing_table.py`, `check_transverse_slopes.py`, `check_slope_2_1.py`, and `final_verify.py`, the SymPy symbol printed as `t` is Zibrowius's variable $u = t_{\mathrm{std}}^{1/2}$, so `t**2 + 2 + t**(-2)` in their stdout equals $t + 2 + t^{-1} = V_t^2$ in standard knot Floer grading.

---

## 2. Proven Statements

### 2.1 Cited Theorems

1. **Elementary & Thickness-1 Parity Lemmas (Lemmas 1–2 of `../proof_blueprint.md`).**
   - Equal $\Delta_K(t)$ and equal total rank force $D(t) = 2 t^{-1}(t - 1)^2 \tilde{R}(t)$ with $\tilde{R}(t^{-1}) = \tilde{R}(t)$.
   - Support in two consecutive $\delta$-gradings $\{d_0, d_0 + 1\}$ plus equal $\Delta_K(t)$ forces $D_{d_0}(t) = D_{d_0+1}(t)$.
   - **Note:** Neither lemma implies $(t + 1)^4 \mid D(t)$, and the mechanism below does **not** require thickness 1.
2. **Zibrowius (arXiv:1909.04267):**
   - **Theorem 0.2:** $\mathrm{HFT}$ commutes with $\mathrm{MCG}(S^2 \setminus 4)$. Hence up to mapping-class equivalence, every Conway mutation may be taken to be $\mathrm{mut}_z$ (permutation $(13)(24)$). On the double branched cover $T^2 = \mathbb{R}^2 / (2\mathbb{Z})^2 \to S^2$, $\mathrm{mut}_z$ lifts to $(x, y) \mapsto (x+1, y+1)$, which fixes every slope $p/q \in \mathbb{Q}\mathrm{P}^1$ (reversing orientation on straight lines avoiding $\mathbb{Z}^2$, hence sending $\mathfrak{r}_X(p/q) \mapsto \mathfrak{r}_{X^{-1}}(p/q)$) and swaps the two opposite puncture pairs $(i_1, i_2) \leftrightarrow (i_3, i_4)$ on every slope $p/q$.
   - **Theorem 0.5:** For any 4-ended tangle $T$ in a $\mathbb{Z}$-homology 3-ball, every component of $\mathrm{HFT}(T)$ is either a rational curve $\mathfrak{r}_X(p/q)$ or an irrational curve $\mathfrak{i}_n(p/q; i_1, i_2)$ with identity local system.
   - **Theorem 0.9 (slope $0/1$ only):** If $\mathrm{HFT}(T)$ contains a component of slope $0/1$, then for a unique absolute lift of the Alexander grading (given a lift of $\delta$),
     $$\mathrm{r}\bigl(\mathfrak{r}_X(\tfrac{0}{1})(T)\bigr) = \mathfrak{r}_{X^{-1}}(\tfrac{0}{1})(T)$$
     and either $\mathrm{r}(\mathfrak{i}_n(\frac{0}{1}; 2, 3)(T)) = \mathfrak{i}_n(\frac{0}{1}; 4, 1)(T)$ (ends $2,3$ on different open components) or $\mathrm{r}(\mathfrak{i}_n(\frac{0}{1}; 2, 3)(T))(t_{2,3} + t_{2,3}^{-1}) = \mathfrak{i}_n(\frac{0}{1}; 4, 1)(T)(t_{4,1} + t_{4,1}^{-1})$ (same open component). When closing to a knot, all components take the same color $u = t^{1/2}$, so both cases yield $\mathrm{r}(f_{2,3}(t)) = f_{4,1}(t)$.
   - **Theorem 1.13 (Glueing):** For a knot $L = L(T_1, T_2)$, $\widehat{\mathrm{HFK}}(L) \otimes V_t \cong \mathrm{HF}(\mathrm{HFT}(\mathrm{mr}(T_1)), \mathrm{HFT}(T_2))$.
3. **Correction on `K14n22185` / `K14n22589` (Moore–Starkston, arXiv:1204.2524v4, Table 1).**
   - `K14n22185` individually has thickness **1** ($a - m \in \{-1, 0\}$) and `K14n22589` individually has thickness **1** ($a - m \in \{0, +1\}$). Their *union* has width 2 ($\{-1, 0, +1\}$) because genus-2 mutation swaps $\delta \leftrightarrow -\delta$. Its difference polynomial $d^{-1}(d+1)(t+1)^2(d t^2 - 2t + d)$ does not vanish at $t = 1$ (it evaluates to $8 d^{-1}(d^2 - 1)$), so it fails $\delta$-invariance and is not a counterexample to any Conway-mutant statement.

### 2.2 Elementary Antisymmetric Factor Lemma (**PROVEN**)

**Lemma (Antisymmetry).** For any Laurent polynomial $h(t) \in \mathbb{Z}[t, t^{-1}]$,
$$(t - t^{-1}) = t^{-1}(t - 1)(t + 1) \;\Big|\; \bigl(h(t) - h(t^{-1})\bigr) \qquad \text{in } \mathbb{Z}[t, t^{-1}].$$

*Proof.* Set $\phi(t) := h(t) - h(t^{-1}) \in \mathbb{Z}[t, t^{-1}]$. Then $\phi(1) = h(1) - h(1) = 0$ and $\phi(-1) = h(-1) - h(-1) = 0$ (since $(-1)^{-1} = -1$). Because $t - 1$ and $t + 1$ are coprime in $\mathbb{Q}[t]$ and both are monic in $\mathbb{Z}[t]$, Euclidean division by $(t - 1)(t + 1) = t^2 - 1$ in $\mathbb{Z}[t]$ leaves remainder $0$ on $t^N \phi(t)$ for $N$ sufficiently large. Dividing back by $t^{N-1}$ yields $\phi(t) = (t - t^{-1})\, q(t)$ with $q(t) \in \mathbb{Z}[t, t^{-1}]$. Moreover $q(t^{-1}) = q(t)$ since both $\phi$ and $t - t^{-1}$ are negated under $t \mapsto t^{-1}$. $\square$

### 2.3 Conditional Master Theorem (**PROVEN, CONDITIONAL ON MISSING LEMMAS A–D**)

**Theorem (Conditional).** Let $K_1 = L(T_1, T_2)$ and $K_2 = L(T_1, \mathrm{mut}_z(T_2))$ be Conway mutant knots in $S^3$ (of **any** $\delta$-thickness). Assume Missing Lemmas **A, B, C, D** below hold. For each slope $p/q$, index $n, m \ge 1$, and $\delta$-grading $d_1, d_2$, write the conjugation-symmetric pair of slope-$p/q$ irrational components at $(d_1, d_2)$ in $\mathrm{HFT}(\mathrm{mr}(T_1))$ and $\mathrm{HFT}(T_2)$ as
$$\delta^{d_1}\bigl(f_{1,n,d_1}(t)\,\mathfrak{i}_n(P) \oplus f_{1,n,d_1}(t^{-1})\,\mathfrak{i}_n(Q)\bigr), \qquad \delta^{d_2}\bigl(f_{2,m,d_2}(t)\,\mathfrak{i}_m(P) \oplus f_{2,m,d_2}(t^{-1})\,\mathfrak{i}_m(Q)\bigr),$$
with $f_{1,n,d_1}(t) \in \mathbb{Z}[t, t^{-1}]$ and $g_{2,m,d_2}(t) := f_{2,m,d_2}(t)/V_t \in \mathbb{Z}[t, t^{-1}]$ (or symmetrically with $1 \leftrightarrow 2$). Then:
$$\Delta P(t, d) = \sum_{p/q,\, n, m,\, d_1, d_2} \min(n, m)\, d^{d_1 + d_2}(1 + d)(t + 2 + t^{-1})\bigl(f_{1,n,d_1}(t) - f_{1,n,d_1}(t^{-1})\bigr)\bigl(g_{2,m,d_2}(t) - g_{2,m,d_2}(t^{-1})\bigr),$$
and consequently $(1 + d)(t - 2 + t^{-1})(t + 2 + t^{-1})^2 = (1 + d)\,t^{-3}(t - 1)^2(t + 1)^4$ divides $\Delta P(t, d)$ in $\mathbb{Z}[t^{\pm 1}, d^{\pm 1}]$.

*Proof.* By Theorem 1.13 and bilinearity of $\mathrm{HF}$, $\Delta P(t, d)\cdot V_t$ is the sum over all pairs $(\gamma_1, \gamma_2) \in \mathrm{HFT}(\mathrm{mr}(T_1)) \times \mathrm{HFT}(T_2)$ of $\mathrm{HF}(\gamma_1, \gamma_2) - \mathrm{HF}(\gamma_1, \mathrm{mut}_z(\gamma_2))$. By Missing Lemma B (and Missing Lemma A for rational-vs-rational), rational-vs-rational terms cancel; by Missing Lemma C(3) (together with Missing Lemma A), terms with $\gamma_1$ rational and $\gamma_2$ irrational cancel; by Missing Lemma B, terms with $\gamma_1$ irrational and $\gamma_2$ rational cancel (since $\mathrm{mut}_z$ changes only the local system $X \mapsto X^{-1}$ on $\gamma_2$); by Missing Lemma C(2), transverse irrational pairs cancel; and by Missing Lemma C(1), parallel pairs satisfy $\mathrm{HF}(\mathfrak{i}_n(P), \mathfrak{i}_m(P)) - \mathrm{HF}(\mathfrak{i}_n(P), \mathfrak{i}_m(Q)) = \min(n, m)(1 + d)(t + 2 + t^{-1})$. By Missing Lemma A, $\mathrm{mut}_z$ swaps $(P, Q)$ while keeping $f$ and $f^{-1}$, so each $(n, m, d_1, d_2)$ term contributes
$$\bigl[(f_1 f_2 + \bar{f}_1 \bar{f}_2) - (f_1 \bar{f}_2 + \bar{f}_1 f_2)\bigr] \min(n, m)\, d^{d_1+d_2}(1+d)(t+2+t^{-1}) = (f_1 - \bar{f}_1)(f_2 - \bar{f}_2) \min(n, m)\, d^{d_1+d_2}(1+d)(t+2+t^{-1}),$$
where $\bar{f}(t) := f(t^{-1})$. Dividing both sides by $V_t$ replaces $f_2 - \bar{f}_2$ by $g_2 - \bar{g}_2$ (since $\overline{V_t} = V_t$). By Missing Lemma D and the Antisymmetry Lemma, $(t - t^{-1})$ divides both $f_1 - \bar{f}_1$ and $g_2 - \bar{g}_2$. Hence $(t - t^{-1})^2 (t + 2 + t^{-1}) = (t - 2 + t^{-1})(t + 2 + t^{-1})^2 = t^{-3}(t - 1)^2(t + 1)^4$ divides every summand, and $(1 + d)$ divides every summand. $\square$

---

## 3. Missing Lemmas (**OPEN / NOT YET PROVEN**)

- **Missing Lemma A (General-Slope Bigraded Conjugation Symmetry) — OPEN / NOT YET PROVEN.**
  Zibrowius Theorem 0.9 holds for **every** slope $p/q \in \mathbb{Q}\mathrm{P}^1$, not just $0/1$ (explicitly conjectured in arXiv:1909.04267 after Theorem 0.9).
- **Missing Lemma B (Non-Self-Inverse Rational Local Systems) — OPEN / NOT YET PROVEN.**
  No component $\mathfrak{r}_X(p/q)$ of $\mathrm{HFT}(T)$ for a 4-ended tangle in a $\mathbb{Z}$-homology 3-ball has a non-self-inverse local system $X \not\sim X^{-1}$ at nonzero Alexander grading (cf. Question 3.8 of arXiv:1909.04267), **or** $\mathrm{HF}(\mathfrak{r}_X(p/q) - \mathfrak{r}_{X^{-1}}(p/q), \gamma)$ vanishes / carries the same factor.
- **Missing Lemma C (Universal Irrational Pairing Formula) — OPEN / NOT YET PROVEN.**
  For all $n, m \ge 1$ and all slopes $p_1/q_1, p_2/q_2 \in \mathbb{Q}\mathrm{P}^1$ (with opposite puncture pairs $\{P, Q\}$ on $p_2/q_2$ and $P'$ on $p_1/q_1$), after centering gradings symmetrically:
  1. If $p_1/q_1 = p_2/q_2$ (with $P' = P$): $\mathrm{HF}(\mathfrak{i}_n(P), \mathfrak{i}_m(P)) = \min(n, m)(1 + d)(t + 2 + t^{-1})$ and $\mathrm{HF}(\mathfrak{i}_n(P), \mathfrak{i}_m(Q)) = 0$.
  2. If $p_1/q_1 \ne p_2/q_2$: $\mathrm{HF}(\mathfrak{i}_n(p_1/q_1; P'), \mathfrak{i}_m(p_2/q_2; P)) = \mathrm{HF}(\mathfrak{i}_n(p_1/q_1; P'), \mathfrak{i}_m(p_2/q_2; Q))$.
  3. For any slope $p_1/q_1$: $\mathrm{HF}(\mathfrak{r}(p_1/q_1), \mathfrak{i}_m(p_2/q_2; P)) = \mathrm{HF}(\mathfrak{r}(p_1/q_1), \mathfrak{i}_m(p_2/q_2; Q))$.
  *(Verified only on the finite truncation cases in Section 4.1 below.)*
- **Missing Lemma D (Alexander-Shift Integrality / $V_t$ Parity) — OPEN / NOT YET PROVEN.**
  In every matching-slope pair contributing to a knot $L(T_1, T_2)$, after factoring out $V_t = t^{1/2} + t^{-1/2}$ from one side, both $f_{1,n,d_1}(t)$ and $g_{2,m,d_2}(t) = f_{2,m,d_2}(t)/V_t$ lie in $\mathbb{Z}[t, t^{-1}]$ (not in $t^{1/2}\mathbb{Z}[t, t^{-1}]$ with nonzero evaluation at $t = -1$).
  - **Why this is the sharpest possible obstruction:** From $h = A - \delta \in \mathbb{Z}$, a curve $\mathfrak{i}_n$ shifted by $\delta \in \mathbb{Z} + \frac{1}{2}$ relative to $\mathfrak{r}$ carries $A \in \mathbb{Z} + \frac{1}{2}$. If a real 4-ended tangle realized $f_1(t) = t^{1/2}$ (no $V_t$ factor) paired with $f_2(t) = t^{1/2} V_t = t + 1$ (so $g_2(t) = t^{1/2}$), both mutants would have valid integer-graded polynomials $(t + t^{-1})(1+d)(t+2+t^{-1})$ and $2(1+d)(t+2+t^{-1})$, while their difference would be
    $$(1 + d)(t - 2 + t^{-1})(t + 2 + t^{-1}) = (1 + d)\,t^{-2}(t - 1)^2(t + 1)^2,$$
    giving $m_{-1}(D) = 2$ (violating $(t+1)^4 \mid D(t)$). Whether $\mathrm{CFT}^-(T)$-extendibility forbids this is **OPEN**.

---

## 4. Verified Computational Tables

All tables below were reproduced directly by running the copied scripts inside `c:\github\paper\knotai-slice-genus-gap\v9_deep_structure\peculiar_modules\`.

### 4.1 Exact $\mathbb{F}_2$ Peculiar-Module Pairings (Finite Word-Length Truncation $L$)

In `compute_mor.py`, morphisms are truncated to algebra word length $\le L$; boundary artifacts appear near $d^{L/2}$ (and $d^{L/2 - 1}$ for some pairs) and move rightward as $L$ increases. Powers of `t` in stdout represent $u = t_{\mathrm{std}}^{1/2}$.

| Pairing (script, $L$) | Non-boundary term in $(d, u)$ | Diff (same $-$ opp) |
| --- | --- | --- |
| $\mathrm{HF}(\mathfrak{r}(0/1), \mathfrak{r}(1/0))$ (`compute_pairing_table.py`, $L=12$) | $d^{1/2}(u + u^{-1}) = d^{1/2} V_t$ | normalization check |
| $\mathrm{HF}(\mathfrak{i}_1(0/1; 4,1), \mathfrak{r}(1/0))$ (`compute_pairing_table.py`, $L=12$) | $u^2 + 2 + u^{-2} = V_t^2$ | `0` vs `(2,3)` |
| $\mathrm{HF}(\mathfrak{r}(2/1), \mathfrak{i}_1(0/1; 4,1))$ (`final_verify.py`, $L=12$) | $d u^{-3}(u + u^{-1})^3$ | `0` vs `(2,3)` |
| $\mathrm{HF}(\mathfrak{i}_1(0/1; 4,1), \mathfrak{i}_1(0/1; 4,1))$ (`compute_mor.py` $L=10,14$; `check_slope_2_1.py` $L=12$; `check_transverse_slopes.py` $L=16$) | $(1 + d)(u^2 + 2 + u^{-2})$ | $(1+d)(u^2+2+u^{-2})$ |
| $\mathrm{HF}(\mathfrak{i}_1(0/1; 4,1), \mathfrak{i}_2(0/1; 4,1))$ (`compute_mor.py` $L=14$; `check_slope_2_1.py` $L=12$) | $(1 + d)(u^2 + 2 + u^{-2})$ | $(1+d)(u^2+2+u^{-2})$ |
| $\mathrm{HF}(\mathfrak{i}_2(0/1; 4,1), \mathfrak{i}_2(0/1; 4,1))$ (`check_slope_2_1.py`, $L=12$) | $2(1 + d)(u^2 + 2 + u^{-2})$ | $2(1+d)(u^2+2+u^{-2})$ |
| $\mathrm{HF}(\mathfrak{i}_1(0/1; 4,1), \mathfrak{i}_3(0/1; 4,1))$ (`final_verify.py`, $L=10$) | $(1 + d)(u^2 + 2 + u^{-2})$ | $(1+d)(u^2+2+u^{-2})$ |
| $\mathrm{HF}(\mathfrak{i}_2(0/1; 4,1), \mathfrak{i}_3(0/1; 4,1))$ (`final_verify.py`, $L=10$) | $2(1 + d)(u^2 + 2 + u^{-2})$ | $2(1+d)(u^2+2+u^{-2})$ |
| $\mathrm{HF}(\mathfrak{i}_1(0/1; 4,1), \mathfrak{i}_1(1/0; 1,2))$ vs `(3,4)` (`compute_pairing_table.py`, $L=12$) | $d^{1/2}(u + u^{-1})^3$ | `0` |
| $\mathrm{HF}(\mathfrak{i}_1(0/1; 4,1), \mathfrak{i}_1(1/1; 2,4))$ vs `(1,3)` (`check_transverse_slopes.py`, $L=12$) | $u^{-1}(u + u^{-1})^3$ | `0` (only $d^5, d^6$ cutoff) |
| $\mathrm{HF}(\mathfrak{i}_1(0/1; 4,1), \mathfrak{i}_1(2/1; 1,4))$ vs `(2,3)` (`check_slope_2_1.py`, $L=10,14$) | $d^{1/2} u^{-1}(u + u^{-1})^4$ | `0` |
| $\mathrm{HF}(\mathfrak{i}_2(0/1; 4,1), \mathfrak{i}_1(2/1; 1,4))$ vs `(2,3)` (`final_verify.py`, $L=10$) | (same non-boundary terms) | `0` |
| $\mathrm{HF}(\mathfrak{i}_1(0/1; 4,1), \mathfrak{i}_1(2/3; 1,4))$ vs `(2,3)` (`check_slope_2_1.py`, $L=12$) | $u^2(u + u^{-1})^4$ | `0` |

### 4.2 Representative Knot $\delta$-Slices & Higher-Crossing Mutants (SnapPy `knot_floer_homology`)

Standard variable $t$ ($A \in \mathbb{Z}$). From `inspect_slices.py`, `final_verify.py`, `test_pretzel_thick.py`, `test_true_th2.py`:

| Pair | $g_3$ | rk | $\delta$ range (th) | Shifted $\Delta P(t, d)$ | Realizing $(f_1, g_2)$ note |
| --- | --- | ---: | --- | --- | --- |
| `11n34` / `11n42` (Conway/KT) | $(3,2)$ | 33 | $[0,1]$ (1) | $(d+1)(t-1)^2(t+1)^4$ | $(t,\, t+1)$ matches $d=1$ slices verbatim |
| `P(2,3,-3,-3)` / `P(2,-3,3,-3)` | $(3,2)$ | 25 | $[-1,0]$ (1) | $(d+1)(t-1)^2(t+1)^4$ | diff verified by `test_pretzel_thick.py`; individual $d=-1$ slices from session `compute_exact_conway_pairing.py` (not copied) |
| `T(2,-3)+T(2,-3)*R(2,1)` / mut | $(2,3)$ | 41 | $[-1,0]$ (1) | $-(d+1)(t-1)^2(t+1)^4$ | $(t,\, t)$ matches $d=-1$ slices verbatim |
| `P(4,3,-3,-3)` / `P(4,-3,3,-3)` | $(4,2)$ | 41 | $[0,1]$ (1) | $(d+1)(t-1)^2(t+1)^4(t^2+t+1)$ | $(t^2+t,\, t)$ matches $d=1$ slices verbatim |
| `P(2,3,-5,-3)` / `P(2,-5,3,-3)` | $(4,3)$ | 43 | $[-2,-1]$ (1) | $(d+1)(t-1)^2(t+1)^4(t^2+1)$ | $(t,\, t^2)$ matches $d=-2$ slices verbatim |
| `P(2,3,-5,-5)` / `P(2,-5,3,-5)` | $(5,4)$ | 81 | $[-3,-2]$ (1) | $(d+1)(t-1)^2(t+1)^4(t^2+1)^2$ | $(t^2,\, t^2)$ matches $d=-3$ slices verbatim |
| `13n3723` / `13n3726` | $(4,3)$ | 145 | $[0,1]$ (1) | $(d+1)(t-1)^2(t+1)^6$ | $(t,\, t^2+2t+1)$ matches $d=1$ slices verbatim |
| `K14n1681` / `K14n2096` | $(4,3)$ | 131 | $[0,1]$ (1) | $(d+1)(t-1)^2(t+1)^4(t^2+3t+1)$ | algebraic realization: $(t,\, t^2+3t+2)$ + invariant $(t+t^{-1})$ (tangle not decomposed) |
| `K14n4056` / `K14n4179` | $(3,2)$ | 137 | $[0,1]$ (1) | $3(d+1)(t-1)^2(t+1)^4$ | $d=1$ gives $(t+1)^4(3t^2-t+3)/t^3$ vs $5(t+1)^4/t^2$ |
| `T(-3,5)+B3[1,2,1,2,1,2,1,2,1,2,1]` / mut | $(3,4)$ | 33 | $[0,2]$ (**2**) | $-(d+1)(t-1)^2(t+1)^4(t^2+1)$ | genuine 19c thickness-2 Conway mutant; $d^2$ cancels identically |

- `K14n1681` / `K14n2096` row is an algebraic realization only; the tangle was not decomposed into peculiar modules. `P(2,3,-3,-3)` individual $d=-1$ slices (`(t^2+t^{-2})(t+2+t^{-1})` vs `2(t+2+t^{-1})`) and `r(1/2)` pairing were checked in scratch scripts not copied into this folder; `T(2,-3)+T(2,-3)*R(2,1)` in `final_verify.py` reproduces the same $d=-1$ slices verbatim.

---

## 5. Exact Reproduction Commands & Exit Codes

All commands executed from `c:\github\paper\knotai-slice-genus-gap\v9_deep_structure\peculiar_modules` using `c:\github\paper\knotai-slice-genus-gap\.venv\Scripts\python.exe` (note: `compute_mor.py` emits two harmless `SyntaxWarning: invalid escape sequence '\ '` docstring warnings):

| Command | Observed Exit Code | Covers |
| --- | ---: | --- |
| `c:\github\paper\knotai-slice-genus-gap\.venv\Scripts\python.exe peculiar_pairing.py` | `0` | `i_1, i_2` module builder & $d^2 = p^4 + q^4$ check |
| `c:\github\paper\knotai-slice-genus-gap\.venv\Scripts\python.exe compute_mor.py` | `0` | `HF(i_1, i_1)`, `HF(i_1, i_2)` at $L=10, 14$ |
| `c:\github\paper\knotai-slice-genus-gap\.venv\Scripts\python.exe compute_pairing_table.py` | `0` | `HF(r(0/1), r(1/0))`, `HF(i_1(0/1), r(1/0))`, `HF(i_1(0/1), i_1(1/0))` at $L=12$ |
| `c:\github\paper\knotai-slice-genus-gap\.venv\Scripts\python.exe check_slope_2_1.py` | `0` | `0/1` vs `2/1` ($L=10,14$), `0/1` vs `2/3` ($L=12$), `i_1/i_2` ($L=12$) |
| `c:\github\paper\knotai-slice-genus-gap\.venv\Scripts\python.exe final_verify.py` | `0` | `r(2/1)` vs `i_1(0/1)`, `i_2(0/1)` vs `i_1(2/1)`, `i_1/i_2` vs `i_3`, Conway/KT & `T23+T23R21` |
| `c:\github\paper\knotai-slice-genus-gap\.venv\Scripts\python.exe check_transverse_slopes.py` | `0` | `P(2,3,-5,-5)`, `T(2,-3)+T*R(p,q)`, `0/1` at $L=16$, `0/1` vs `1/1` at $L=12$ |
| `c:\github\paper\knotai-slice-genus-gap\.venv\Scripts\python.exe inspect_slices.py` | `0` | Exact $\delta$-slices of `11n34/42`, `P(4,3,-3,-3)`, `P(2,3,-5,-3)`, `13n3723/26`, `K14n1681/2096`, `K14n4056/4179` |
| `c:\github\paper\knotai-slice-genus-gap\.venv\Scripts\python.exe test_pretzel_thick.py` | `0` | 4-strand pretzel ($p=2..8$), 4-strand Montesinos, 5-strand pretzel, 2-tangle sum factorization |
| `c:\github\paper\knotai-slice-genus-gap\.venv\Scripts\python.exe test_true_th2.py` | `0` | 6-strand pretzels, `T(p1,p2) + B3(...)` including 19c thickness-2 Conway mutant |
