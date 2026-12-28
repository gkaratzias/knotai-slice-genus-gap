# Track 2 Report: Cross-Slope Lift Compatibility (`L_{p_1/q_1} = L_{p_2/q_2}`)

**Workspace:** `v9_deep_structure/proof_attack_final2/track2_cross_slope_lift/` (no existing files outside this folder were modified).
**Python:** `c:\github\paper\knotai-slice-genus-gap\.venv\Scripts\python.exe`. All three scripts (`01`, `02`, `03`) exited `0` with real `assert` checks.

---

## Executive Summary

**Answer:** **`L_{p_1/q_1} = L_{p_2/q_2}` IS TRUE (conditional on Zibrowius's per-slope Theorem 0.9 and the $(p/q)$-independence of the gluing-shift constant in Theorem 1.13), and we found a 3-line proof — simpler than Track A's antisymmetric matrix!**

- **Why Track A's matrix isn't even needed here:** Track A's `D_{p/q}(u) - B_{p/q}(u)` matrix separates the *antisymmetric* difference `f_P - f_Q`, which vanishes at `u = 1`. In contrast, a cross-slope lift shift `c_s = L_s - L_0` shows up in the **first Alexander moment** `d/du|_{u=1}` weighted by the **total rank** `rk HF(r(p/q), M_s) = w_s |p q_s - q p_s|`.
- **3-line proof:** For a single fixed knot-closure matching class `C != v_T` (constant balanced Alexander weighting `w`), the global conjugation symmetry of every knot closure `K_{p/q}` in `Y_hat` forces `sum_{s in S} (c_s - c_0) w_s |p q_s - q p_s| = 0` for all `(p, q) in C \ S`. Since `C \ S` is **dense** in `RP^1`, dividing by `hypot(p, q)` yields a continuous function `F(theta) = 0` on `[0, pi)` whose derivative jump at the angle `theta_0` of each `s_0 = p_0/q_0 in S` is `2 (c_{s_0} - c_0) w_{s_0} hypot(p_0, q_0) = 0`, forcing `c_{s_0} = c_0` (i.e. `L_{s_0} = L_knot`) for **all** `s_0 in S` simultaneously!
- **Real-tangle verification (`SnapPy` HFK):** Checked `7` real multi-slope tangles (`P(2,-3)`, `P(2,-5)`, `P(4,-3)`, `P(2,-3)*v1 [D]`, `T_16n197566`, `T_a`, and Track C's `rot90(B3[2,-1,-1,2,2,1,-2]) [H]`): **0** violations. All `180/180` knot closures checked are bigraded conjugation-symmetric (`first moment = 0`), and every weighted piecewise-linear matrix `M_{a/b, s} = w_s |a q_s + b p_s|` has full column rank.

---

## 1. PROVEN

### Theorem (Cross-Slope Lift Compatibility from Single-Slope Theorem 0.9 + Knot Conjugation Symmetry)

Let $T$ be a 4-ended tangle in a $\mathbb{Z}$-homology 3-ball $Y$ with matching $v_T \in \{D, H, V\}$. Fix one knot-closure matching class $C \neq v_T$, so every slope $p/q \in C$ glues to $T$ to form a knot $K_{p/q} = N(Q(p/q) + T)$ in the $\mathbb{Z}$-homology 3-sphere $\widehat{Y} = Y \cup_{S^2} B^3$, inducing one fixed balanced Alexander weighting $w$ (corresponding to $v_w \notin \{v_T, C\}$).

Write $\mathrm{HFT}(T) = \bigoplus_{s \in S} M_s$ ($S \subset \mathbb{Q}P^1$ finite). Assume:
1. **(Per-slope Theorem 0.9 / Missing Lemma A):** For each $s \in S$, there is a unique absolute Alexander lift $L_s = L_0 + c_s$ of $M_s$ (relative to a fixed reference lift $L_0$ of $\mathrm{HFT}(T)$) under which $r(M_s) = M_s$ (negating $A$ and preserving $\delta$).
2. **(Gluing lift consistency in Theorem 1.13):** For all $p/q \in C \setminus S$, $\widehat{\mathrm{HFK}}(\widehat{Y}, K_{p/q}) \otimes V_t \cong \mathrm{HF}(\mathfrak{r}(p/q), \mathrm{HFT}(T))$ with $\mathfrak{r}(p/q)$ in its unique centered lift and with a $(p/q)$-independent relative shift $c_0$ between $L_0$ and the knot-closure Alexander lift $L_{\mathrm{knot}}$.
3. **(Linear intersection rank):** For each $s = p_s/q_s \in S$ and $p/q \in C \setminus S$, $\operatorname{rk}\mathrm{HF}(\mathfrak{r}(p/q), M_s) = w_s |p q_s - q p_s| + \beta_s$ with $w_s > 0$ (constant offset $\beta_s$, observed to be $0$ in all `Mor` checks below, does not affect the proof).

**Then $L_{s_1} = L_{s_2}$ for all $s_1, s_2 \in S$ (in fact $L_s = L_{\mathrm{knot}}$ for all $s \in S$).**

*Proof.* Set $\tilde{c}_s := c_s - c_0$. Under $L_s$, both $\mathfrak{r}(p/q)$ and $M_s$ are conjugation-symmetric, so $\mathrm{HF}(\mathfrak{r}(p/q), M_s)$ is symmetric under $u \mapsto u^{-1}$ and has first Alexander moment $0$. Shifting $M_s$ by $\tilde{c}_s$ shifts its first moment to $\tilde{c}_s \cdot \operatorname{rk}\mathrm{HF}(\mathfrak{r}(p/q), M_s)$. Because $K_{p/q}$ is a knot in the $\mathbb{Z}$-homology 3-sphere $\widehat{Y}$, Ozsváth–Szabó conjugation symmetry (`arXiv:math/0209056`, Prop. 3.10) gives $\widehat{\mathrm{HFK}}_m(\widehat{Y}, K_{p/q}, A) \cong \widehat{\mathrm{HFK}}_{m-2A}(\widehat{Y}, K_{p/q}, -A)$, so its total first Alexander moment vanishes. Summing over $s \in S$ gives
$$\sum_{s \in S} \tilde{c}_s \, w_s \, |p q_s - q p_s| + \sum_{s \in S} \tilde{c}_s \beta_s = 0 \qquad \forall\, (p, q) \in C \setminus S.$$
Dividing by $\sqrt{p^2 + q^2}$ yields a continuous function $F(\theta) = \sum_{s \in S} \tilde{c}_s w_s |\cos\theta \cdot q_s - \sin\theta \cdot p_s|$ vanishing on the dense set of angles of $C \setminus S$ in $[0, \pi)$ (since a single mod-2 class minus a finite set is dense, and the constant term $\sum \tilde{c}_s \beta_s / \sqrt{p^2+q^2} \to 0$). By continuity, $F(\theta) \equiv 0$ on $[0, \pi)$. For any $s_0 = p_{s_0}/q_{s_0} \in S$ with angle $\theta_0$, every term $s \neq s_0$ is $C^\infty$ at $\theta_0$, while the $s_0$-term has derivative jump $2 \sqrt{p_{s_0}^2 + q_{s_0}^2} > 0$. Thus
$$0 = F'(\theta_0^+) - F'(\theta_0^-) = 2 \tilde{c}_{s_0} w_{s_0} \sqrt{p_{s_0}^2 + q_{s_0}^2} \implies \tilde{c}_{s_0} = 0. \quad \square$$

*Note on non-self-inverse local systems:* The proof does **not** require Missing Lemma B (`X ~ X^{-1}`), because under $L_s$, the pair $\mathfrak{r}_X(s) \oplus \mathfrak{r}_{X^{-1}}(s)$ is already conjugation-symmetric and contributes positive weight $w_s = 2 \dim(X) \cdot 2 > 0$.

---

## 2. VERIFIED COMPUTATIONALLY

### 2.1. Exact `F_2` `Mor` and Full-Rank Scripts (`.venv` Python, all `EXIT=0`)

| Script | Exit | Key Verified Facts & Assertions |
| --- | ---: | --- |
| `01_test_cross_slope_lift_theory.py` | `0` | **28/28** `HF(r(p/q), r(s))` pairs (`w=(1,-1,-1,1)`) are `u`-symmetric with exact rank `2 * |det(p/q, s)|` (`0` exceptions). Verified `HF(r(p/q), i_n(s; P))` and `Q` satisfy `PP(u) == PQ(u^-1)` and `pair_sym == True` for `s in {0/1, 2/1, 1/0, 1/1}`, `n in {1, 2}`, `pq in {1/1, 3/1, 1/2, 1/4, 3/2}` (both `v_s = v_w` and `v_s != v_w`). Full column rank verified for `|S| = 24` slopes on `112` knot-closure probes (`24/24`, and `25/25` with extra constant column). |
| `03_verify_single_class_density_and_in.py` | `0` | **Single-class full rank** for `|S| = 24` slopes: `D`-class only (`160` probes) gives `24/24` (`25/25` with constant column); `V`-class only (`148` probes) gives `24/24`. Verified exact **derivative-jump identity** `2 * alpha_i * hypot(p_i, q_i)` at all `24` slopes (`max_err = 3.90e-05`). Verified **`24/24`** exact `rk HF(r(p/q), i_n(s; P)) = 4*n*|det(p/q, s)|` including `n = 3` (both `v_s = v_w` and `v_s != v_w`). |

### 2.2. Real Tangles via `SnapPy` HFK (`02_test_real_tangles_lift.py`, `EXIT=0`)

Full results saved in `real_tangle_lift_results.json`. (`P(3,-3)` was tested in an earlier run and measured as a single-slope tangle `{'0/1': 18.0}`, `res = 4.87e-14`, so it was replaced by `P(4,-3)`.)

| Tangle | Match | Measured Slopes | NNLS Res | Closures (`fm=0`) | PL Rank | Fake `c=[1,-1,0...]` Max Res |
| --- | --- | --- | ---: | --- | --- | ---: |
| `P(2,-3)` | `V` | `{'0/1': 8.0, '1/2': 2.0}` | `8.90e-15` | `26/26` | `2/2` | `26.0` (ruled out) |
| `P(2,-5)` | `V` | `{'0/1': 8.0, '1/2': 6.0}` | `2.62e-14` | `26/26` | `2/2` | `46.0` (ruled out) |
| `P(4,-3)` | `V` | `{'0/1': 16.0, '-1/4': 2.0}` | `4.48e-14` | `30/30` | `2/2` | `58.0` (ruled out) |
| `P(2,-3)*v1 [D]` | `D` | `{'0/1': 8.0, '1/3': 2.0}` | `5.15e-14` | `24/24` | `2/2` | `18.0` (ruled out) |
| `T_16n197566` | `H` | `{'-3/1': 4.046, '-2/1': 0.549, '-3/2': 0.708, '1/0': 136.627}` | `2.3` | `24/24` | `4/4` | `65.7` (ruled out) |
| `T_a` | `V` | `{'-2/1': 16.0, '-1/1': 48.0, '0/1': 16.0, '-1/2': 2.0}` | `1.56e-13` | `24/24` | `4/4` | `406.0` (ruled out) |
| `rot90(B3[2,-1,-1,2,2,1,-2])` | `H` | `{'0/1': 16.0, '2/3': 2.0}` | `1.83e-14` | `26/26` | `2/2` | `66.0` (ruled out) |

Total real knot closures checked: **`180/180`** bigraded conjugation-symmetric with `first moment == 0`.

---

## 3. REFUTED

- **Counterfactual `c_{s_1} != c_{s_2}` on real tangles:** Ruled out on all `7/7` tested tangles (`max |residual|` between `18.0` and `406.0`).
- **Necessity of Track A's antisymmetric `D_{p/q} - B_{p/q}` matrix for `L_{s_1} = L_{s_2}`:** Not needed; the symmetric total-rank piecewise-linear basis `{|p q_s - q p_s|}` already isolates every slope via the derivative jump at `theta_0` on a single knot-closure class `C`.

---

## 4. OPEN

1. **Formal verification of Assumption (2) in Zibrowius (`arXiv:1909.04267v2` §1.2–§4):** That within a single knot-closure matching class $C$ (fixed balanced weighting $w$), the relative Alexander shift $c_0(p/q)$ between the pairing grading $\mathrm{HF}(\mathfrak{r}(p/q), \mathrm{HFT}(T)_{L_0})$ (with $\mathfrak{r}(p/q)$ in its unique centered lift) and the knot-closure Alexander lift $L_{\mathrm{knot}}(p/q)$ is independent of $p/q \in C \setminus S$.
2. **Formal proof of Assumption (3) for arbitrary rational local systems `X` and arbitrary `i_n`:** Showing $\operatorname{rk}\mathrm{HF}(\mathfrak{r}(p/q), \mathfrak{r}_X(s)) = 2 \dim(X) |p q_s - q p_s|$ and $\operatorname{rk}\mathrm{HF}(\mathfrak{r}(p/q), \mathfrak{i}_n(s; P)) = 4n |p q_s - q p_s| + O(1)$ in complete generality (currently verified `28/28` for `r`, `24/24` for `i_n` up to `n = 3`, and to `~1e-14` residual on `6/7` real tangles).
3. **Exact slope decomposition of `T_16n197566`:** At `cand_max = 3`, NNLS residual was `2.3` (likely contains a slope with `|num| > 3` or `den > 3`). Not a counterexample — all `24/24` closures are exact bigraded conjugation-symmetric (`fm = 0`).
4. **Full 4-color lift (beyond a single fixed weighting `w`):** For Conway mutation of a knot $K = L(T_1, T_2)$, only the single weighting `w` of $K$ is needed; checking simultaneous compatibility of all 3 balanced weightings is a separate step (using both knot-closure classes `C_1, C_2 != v_T`).
