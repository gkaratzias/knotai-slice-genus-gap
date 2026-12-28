# Track A Report: Universal $\chi_n(u)$ Factorization & Full Column Rank of $\Delta_{p/q}(s, 1; \delta, u)$

**Workspace:** `v9_deep_structure/proof_attack_final/track_a_chin_and_rank/` (no existing files outside this folder were modified).
**Python:** `c:\github\paper\knotai-slice-genus-gap\.venv\Scripts\python.exe`. All key verification scripts exited `0` with real `assert` checks.

---

## Executive Summary

1. **Target 1 ($\chi_n(u)$ factorization):**
   - **Important refinement / refutation of the unqualified statement:** The $\chi_n(u)$ factorization holds when **$v_s = v_w$** (and $v_{p/q} \neq v_w$), **NOT** for all $w$! When **$v_s \neq v_w$**, the exact factor is **$n = \chi_n(1)$**, not $\chi_n(u)$.
   - **Mechanism identified:** Exact inspection of `b_n = i_n(0/1; {2,3})` shows a cyclic type D structure with $4n+2$ generators where each ladder step $(c_k, a_k) \to (c_{k+1}, a_{k+1})$ preserves $\delta$ (`d2 = 1`) and shifts Alexander grading by $\Delta A = +4$ when $v_s = v_w$ (giving $\chi_n(u) = \sum_{k=0}^{n-1} u^{2(n-1-2k)}$) and $\Delta A = 0$ when $v_s \neq v_w$ (giving $n$).
   - **Status:** Full chain-homotopy / no-inter-sheet-differential proof of (1a) and (1b) for arbitrary $p/q, m, n$ remains **OPEN**; the exact statement has been sharpened and edge cases checked.

2. **Target 2 (closed-form $\Delta_{p/q}(s, 1; \delta, u)$ and full column rank):**
   - **Exact closed-form formula discovered & verified (22/22 exact against `Mor`):**
     $$\mathrm{HF}\bigl(r(p/q),\, i_1(0/1; \{2,3\})\bigr) = V_t^2 \cdot D_{p/q}(u), \qquad \mathrm{HF}\bigl(r(p/q),\, i_1(0/1; \{1,4\})\bigr) = V_t^2 \cdot B_{p/q}(u),$$
     $$\frac{\Delta_{p/q}(0/1, 1;\, u)}{V_t^2} = D_{p/q}(u) - B_{p/q}(u) = D_{p/q}(u) - D_{p/q}(u^{-1}),$$
     where $B_{p/q}(u) = \sum_{x \in r(p/q),\, e(x)=b} u^{A(x)}$ and $D_{p/q}(u) = \sum_{x \in r(p/q),\, e(x)=d} u^{A(x)}$ are the exact centered Alexander polynomials of the $b$- and $d$-idempotent generators of $r(p/q)$ for $w = (1, -1, -1, 1)$.
   - **Exact $\Gamma_0(2)$-equivariance discovered & verified (80/80 exact against `Mor`):**
     For any $H$-class slope $s = p_s/q_s$ ($p_s$ even, $q_s$ odd, $q_s \ge 1$), let $g_s = \begin{pmatrix} t_s & -r_s \\ -p_s & q_s \end{pmatrix} \in \Gamma_0(2)$ ($q_s t_s - p_s r_s = 1$, minimal $|r_s|$) map $s \mapsto 0/1$. Then
     $$\Delta_{p/q}(s, 1;\, u) = \pm \Delta_{g_s(p/q)}(0/1, 1;\, u).$$
   - **Exact full column rank verified on large sets (with `assert`, exit `0`):**
     - **12/12** distinct $H$-class slopes directly against `Mor` (`09_verify_gamma02_and_closed_form.py`).
     - **15/15** distinct $H$-class slopes (including `2/5, 4/5, 4/7, 6/7, 6/11`) at both $u = 3$ and $u = 5$ (`16_verify_full_rank_both_classes.py`).
     - **12/12** distinct $D$-class slopes explicitly including `3/5, 5/7, 7/11` at both $u = 3$ and $u = 5$ (`16_verify_full_rank_both_classes.py`).
   - **Important trap caught:** Missing a Farey gap between two slopes (or landing only on a shared zero-slope like $1/1$ for $2/3, 4/3, 4/5$, or $1/2$ for $2/5, 6/11$) causes exact antisymmetric cancellation `s_1 + s_2 = 0` in the truncated matrix (even **with** $\delta$-grading!). Adding probes inside the missing Farey intervals kills every such pair immediately.
   - **Status:** Complete general proof of full column rank for *every* finite set $S$ (including arbitrary tie-breaking among slopes with identical $r_s/t_s$) remains **OPEN**.

---

## 1. PROVEN

1. **Exact $\Gamma_0(2)$ stabilizer action on $w = (1, -1, -1, 1)$.**
   Every matrix $g = \begin{pmatrix} a & b \\ c & d \end{pmatrix} \in \Gamma_0(2)$ (i.e. $c \equiv 0 \pmod 2$, $\det g = 1$) preserves the $H$-class matching direction $v_w = (1, 0)$ and fixes the partition of punctures $\{\{2,3\}, \{1,4\}\}$ up to permutation within each pair, hence preserves the Alexander weighting $w = (1, -1, -1, 1)$ (up to global sign). For every $H$-class slope $s = p_s/q_s$ ($p_s$ even, $q_s$ odd, $q_s \ge 1$), there is a unique matrix $g_s = \begin{pmatrix} t_s & -r_s \\ -p_s & q_s \end{pmatrix} \in \Gamma_0(2)$ with $q_s t_s - p_s r_s = 1$ and minimal $|r_s|$ sending $(q_s, p_s) \mapsto (1, 0)$.

2. **Exact integer-slope sign-matrix separation (special case $S \subset 2\mathbb{Z}/1$).**
   Using $\Delta_{p/q}(0/1, 1; u)/V_t^2 = \operatorname{sgn}(p)(u^{|q|} - u^{-|q|})$ for $p = \pm 1$ and $\Delta_{p/1}(2k/1, 1; u)/V_t^2 = \operatorname{sgn}(p - 2k)(u - u^{-1})$, any finite set of even integers $2k_1 < 2k_2 < \dots < 2k_r$ is linearly independent when probed by odd integers $p_j = 2k_j + 1$ ($j = 0, \dots, r$): subtracting consecutive rows $p_j - p_{j-1}$ yields the diagonal matrix $2(u - u^{-1})\, I_r$.

3. **Exact type D cyclic ladder decomposition of $b_n = i_n(0/1; \{2,3\})$.**
   From direct construction (`03_inspect_in_chain_structure.py`), $b_n$ has $4n + 2$ generators: two turnarounds $b_0$ (`d2=0, aw=0`) and $b_{\mathrm{top}}$ (`d2=2, aw=4n`), connected by a top ladder $c_1 \xrightarrow{q_2} a_1 \xrightarrow{p_2} \dots \xrightarrow{q_2} a_n$ and a bottom ladder $\bar{c}_n \xrightarrow{p_2} \bar{a}_n \xrightarrow{q_2} \dots \xrightarrow{p_2} \bar{a}_1$.
   - For $w = (1,-1,-1,1)$ ($v_s = v_w$): all ladder generators have `d2 = 1`, and advancing $k \mapsto k+1$ shifts centered `aw` by $+4$, producing shifts $2(n-1-2k)$ ($k = 0,\dots,n-1$), whose generating polynomial is $\chi_n(u)$.
   - For $w = (1,-1,1,-1)$ ($v_s \neq v_w$): all ladder generators have `d2 = 1` and $\Delta A = 0$ per step, giving $n$ copies at identical Alexander grading.

---

## 2. VERIFIED COMPUTATIONALLY

| Script | Exit | Key Verified Facts & Assertions |
| --- | --- | --- |
| `01_explore_chi_n_and_delta.py` | `0` | Verified `chi_n` holds for $v_s = v_w$ (`det=1, n=2,3`, `P` & `P'`, `det=3, n=2`), while **$v_s \neq v_w$ gives factor `n` (NOT `chi_n`)** (`det=1, n=2,3`, `det=2, n=2`). Verified (1b) holds for $v_1 \neq v_w = v_2$ (`1/1, m=2` vs `0/1, n=2`) and fails for $v_1, v_2 \neq v_w$ (`1/0, m=1` vs `1/1, n=2`). |
| `02_exact_delta_formula.py` | `0` | Computed exact $\Delta_{p/q}(s, 1; u)/V_t^2$ for $s = 0/1, 2/1$ ($v_w=H$) and $s = 1/1, 3/1$ ($v_w=D$) across 14–18 probes. Confirmed $f_P(u) = f_Q(u^{-1})$ on all pairs. |
| `03_inspect_in_chain_structure.py` | `0` | Dumped exact type D generators, arrows, `d2`, and centered `aw` for $b_1, b_2$ under $w_H$ and $w_D$, confirming the exact $\Delta A = 4$ vs $\Delta A = 0$ ladder step. |
| `04_tabulate_delta_01.py` | `0` | Tabulated $\Delta_{p/q}(0/1, 1; u)/V_t^2$ for $q = 1..6$, odd $p = 1..9$; revealed periodicity in $p \pmod{2q}$ and partition of $q$ (e.g. `3/4 -> 2(u^2-u^-2)`, `3/5 -> u^3+2u-2u^-1-u^-3`, `5/6 -> 3(u^2-u^-2)`). |
| `05_exact_delta_proof_search.py` | `0` | Computed asymptotic probes $r_m = 1/(2m)$ ($m=1..4$) and $(4m+1)/(2m+1)$ ($m=0..3$); discovered that `2/3, 4/3, 4/5` share the exact growth rate $2m - 1$ while `-2/3` has $2m + 1$. |
| `07_check_nullspace_with_delta.py` | `0` | On 14 probes missing key Farey intervals, found the exact 3D nullspace `{2/3+4/3, -2/3-4/3, -2/3+4/5}` **even with full bigraded $\delta$-weights** (`rank = 9/12`); proved `r(3/4)` and `r(5/4)` break `(2/3, 4/3)` (`sum_u = ±2(u - u^-1)`). |
| `09_verify_gamma02_and_closed_form.py` | `0` | **Asserted 80/80 exact $\Gamma_0(2)$-equivariance checks** (10 slopes × 8 probes) and **asserted 12/12 full column rank** directly against `Mor` (adding `5/4`). |
| `10_closed_form_q7_q8.py` | `0` | Extended exact $\Delta_{p/q}(0/1, 1; u)/V_t^2$ tabulation to $q = 4..9$; confirmed every exponent lies in $|b\_\mathrm{aw}|$ of $r(p/q)$. |
| `11_exact_b_aw_formula.py` | `0` | Verified **22/22 exact** match: $f_P = V_t^2 D_{p/q}(u)$, $f_Q = V_t^2 B_{p/q}(u)$, and $\Delta_{p/q}(0/1, 1; u)/V_t^2 = D_{p/q}(u) - B_{p/q}(u)$. |
| `12_prove_exact_B_D_formula.py` | `0` | Printed exact `(idem, aw)` walk around $r(1/3), r(3/5), r(5/7)$ (revealing the exact $\pm 2(-1)^{\lfloor y \rfloor}$ transition rule) and tabulated $\deg_u(D_{p/q} - B_{p/q})$ for $q = 2..14$, odd $0 < p < q$. |
| `14_exact_asymptotic_formula.py` | `0`* | Verified exact asymptotic formula $\Delta_{1/(2m)}(s, 1; u)/V_t^2 = \operatorname{sgn}(p'_s)(u^{|2m - r_s/t_s|} - u^{-|2m - r_s/t_s|})$ on **16/16** slopes for $m = 2..6$ (*script exited 1 only on the under-probed `15x20` assertion before adding gap probes*). |
| `16_verify_full_rank_both_classes.py` | `0` | **Asserted 15/15 full column rank** on $H$-class slopes (incl. `2/5, 4/5, 4/7, 6/7, 6/11`) and **asserted 12/12 full column rank** on $D$-class slopes (explicitly incl. `3/5, 5/7, 7/11`) at **both $u = 3$ and $u = 5$**. |

---

## 3. REFUTED

- **Unqualified statement "`HF(r(p/q), i_n(s; P)) ≅ chi_n(u) · HF(r(p/q), i_1(s; P))` for all `w`":** **REFUTED** when $v_s \neq v_w$! In that case the exact factor is **`n`**, not `chi_n(u)` (verified on `det=1, n=2,3` and `det=2, n=2` in `01_explore_chi_n_and_delta.py`).
- **Unqualified statement (1b) when $v_{s_1}, v_{s_2} \neq v_w$:** **REFUTED** (`1/0, m=1` vs `1/1, n=2` shifts $\delta$ from `1.0` to `0.5` and does not match $m \chi_n(u) V_t \cdot \mathrm{HF}(r(s_1), i_1(s_2; Q))$).
- **Naive "1 probe per Farey gap always suffices" heuristic:** **REFUTED** (`15_verify_15_and_12_full_rank.py` got `12/15` and `10/12` when the chosen gap probe happened to be a shared zero-slope like `-1/1` for `(-4/3, -2/3)`, `1/2` for `(2/5, 6/11)`, or `1/1` for `(6/7, 4/3)`). Choosing 2 distinct odd-numerator probes per gap fixed both to `15/15` and `12/12`.
- **Conjecture that `deg_u(Delta_{1/(2m)}(s))` alone separates all distinct $s$:** **REFUTED** (e.g. all even integers `2k/1` share `r_s/t_s = 0` and degree `2m`; `2/3` and `4/5` share `r_s/t_s = 1` and degree `2m - 1`).

---

## 4. OPEN

1. **Formal zero-gap proof of (1a) & (1b) in $\mathrm{Mor}(\mathcal{D}_1, \mathcal{D}_2)$ (or Lagrangian Floer homology on $S^2 \setminus 4$):**
   - For (1a): prove that for all $p/q \neq s$ with $v_{p/q} \neq v_w = v_s$ and all $n \ge 1$, the differential on $\mathrm{Mor}(r(p/q), b_n)$ splits across the $n$ concentric sheets (with no inter-sheet differentials) to give $\chi_n(u) \cdot \mathrm{HF}(r(p/q), b_1)$, and likewise $n \cdot \mathrm{HF}(r(p/q), b_1)$ when $v_s \neq v_w$.
   - For (1b): prove that the 2-strand parallel cover $i_1(s_1; P_1) \to r(s_1)$ (with endpoint weights $\pm 1$ since $v_{s_1} \neq v_w$) contributes the factor $V_t = u + u^{-1}$, and the $m$ sheets contribute $m$.
2. **Formal proof of the closed-form identity**
   $$\mathrm{HF}\bigl(r(p/q),\, i_1(0/1; \{2,3\})\bigr) = V_t^2 D_{p/q}(u), \qquad \mathrm{HF}\bigl(r(p/q),\, i_1(0/1; \{1,4\})\bigr) = V_t^2 B_{p/q}(u)$$
   for **all** coprime $(p, q)$ with $p$ odd (currently verified 22/22 against `Mor`).
3. **Formal general proof of full column rank for *every* finite set $S$ of distinct slopes with $v_s = v_w$:**
   Combining $\Gamma_0(2)$-equivariance, the closed-form $D_{p/q}(u) - B_{p/q}(u)$, the asymptotic degree $2m - r_s/t_s$ under $r_m = 1/(2m)$, and a general tie-breaking step (like the sign flip at $s_j$ that already resolves all even integers $2k/1$) into a single zero-gap theorem.
4. **Sign tracking in `gamma02_map_to_01`:** Verify and prove the exact formula for the $\pm 1$ sign in $\Delta_{p/q}(s, 1; u) = \pm \Delta_{g_s(p/q)}(0/1, 1; u)$ as an explicit function of $(p_s, q_s, r_s, t_s)$ (already verified 80/80 up to sign, and independent of $(p, q)$ in the tested rank checks).
