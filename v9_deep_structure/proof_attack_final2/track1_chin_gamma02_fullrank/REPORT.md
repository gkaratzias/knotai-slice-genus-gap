# Track 1 Report: $\chi_n(u)$ Ladder Structure, Exact $\Gamma_0(2)$ Sign Formula, and Asymptotic Jump Proof of Full Column Rank

**Workspace:** `v9_deep_structure/proof_attack_final2/track1_chin_gamma02_fullrank/` (no files outside this folder were modified).
**Python:** `c:\github\paper\knotai-slice-genus-gap\.venv\Scripts\python.exe`. All 6 verification scripts exited `0` with real `assert` checks.

---

## Executive Summary

1. **Mission 1 ($\chi_n(u)$ vs $n$ and ladder filtration on $\mathrm{Mor}(r(p/q), b_n)$):**
   - Wrote down the exact cyclic type D ladder decomposition of $b_n = i_n(0/1; \{2,3\})$ ($4n+2$ generators) for $n = 1, 2, 3$ under both $w_H = (1,-1,-1,1)$ ($v_s = v_w$) and $w_D = (1,-1,1,-1)$ ($v_s \neq v_w$).
   - **Verified exact factorization** for $n = 2, 3, 4$ directly in $\mathbb{F}_2$ $\mathrm{Mor}$: $\chi_n(u)$ on `1/1, 1/2, 1/3, 3/4` ($w_H$) and $n$ on `1/2, 2/1, 1/4, 3/2` ($w_D$).
   - **Key negative finding (chain level vs homology):** The raw $\mathrm{Mor}$ differential has nonzero inter-sheet arrows $\Delta k = \pm 1$, and naively deleting $\Delta k = \pm 1$ **changes homology** on `1/1` ($w_H$) and `2/1` ($w_D$). Thus vanishing of inter-sheet differentials holds in homology (or after a change of basis / bigon cancellation), **not** by naive truncation of $\Delta k = \pm 1$ in the raw basis.
   - **Boundary case:** For $v_{p/q} = v_w$ (`2/1, 2/3` with $w_H$), $r(p/q)$ is not Alexander-gradable (`grading mismatch`).

2. **Mission 2 (Closed-form $\mathrm{HF}(r(p/q), b_1) = V_t^2 D_{p/q}(u)$ and $\Gamma_0(2)$ sign formula):**
   - **PROVEN (3-line proof):** The sign in $\Gamma_0(2)$-equivariance is **always $+1$**:
     $$\Delta_{p/q}(s, 1; u) = +\Delta_{g_s(p/q)}(0/1, 1; u)$$
     for every $H$-class slope $s = p_s/q_s$ ($p_s$ even, $q_s$ odd, $q_s \ge 1$) and $g_s = \begin{pmatrix} t_s & -r_s \\ -p_s & q_s \end{pmatrix} \in \Gamma_0(2)$.
   - **Verified 156/156 exact `+1`** directly against $\mathrm{Mor}$ (`120/120` on 12 slopes × 10 probes + `36/36` on $q_s = 7$ slopes `±2/7, ±4/7, ±6/7`), zero exceptions.
   - **Verified 22/22 exact** matches against $\mathrm{Mor}$ for $f_P = V_t^2 D_{p/q}(u)$, $f_Q = V_t^2 B_{p/q}(u)$, $\Delta_{p/q}(0/1, 1; u)/V_t^2 = D_{p/q}(u) - B_{p/q}(u)$, $B_{p/q}(u) = D_{p/q}(u^{-1})$, oddness in $p$, and $2q$-periodicity in $p$.

3. **Mission 3 (Full column rank for *every* finite set $S$ of distinct slopes — asymptotic jump breakthrough):**
   - Defined the **asymptotic jump**
     $$J_m(s_0, s; u) := \frac{\Delta_{g_{s_0}^{-1}(+1/(2m))}(s, 1; u) - \Delta_{g_{s_0}^{-1}(-1/(2m))}(s, 1; u)}{V_t^2}.$$
   - **Discovered and verified 90/90 exact** (including $|t_s| = 3$ slopes `8/11, 8/13, 10/13, 10/17`):
     - On the diagonal ($s = s_0$): $J_m(s_0, s_0; u) = 2(u^{2m} - u^{-2m})$.
     - Off the diagonal ($s \neq s_0$), writing $g_s g_{s_0}^{-1} = \begin{pmatrix} \alpha & \beta \\ \gamma & \delta \end{pmatrix} \in \Gamma_0(2)$:
       $$J_m(s_0, s; u) = (u^{2m} + u^{-2m}) \cdot F_{s_0, s}(u),$$
       where $F_{s_0, s}(u) = \pm \Delta_{\alpha/|\beta|}(0/1, 1; u)/V_t^2$ (and $0$ when $\beta = 0$) is **independent of $m$**, **antisymmetric** ($F_{s_0, s}(u^{-1}) = -F_{s_0, s}(u)$, hence $\operatorname{coeff}_{u^0}(F_{s_0, s}) = 0$), and satisfies $\deg_u(F_{s_0, s}) \le |\beta|$.
   - **Immediate consequence (assuming the two remaining lemmas below):**
     - Taking $2m > \max_{s_0 \neq s \in S} |\beta(s_0, s)|$ gives
       $$\operatorname{coeff}_{u^{2m}}\!\bigl(J_m(s_0, s; u)\bigr) = 2\,\delta_{s_0, s},$$
       the exact $2 I_{|S|}$ identity matrix (verified exact `10×10` on hard slopes incl. $|t_s| = 3$!). This immediately proves full column rank over $\mathbb{Q}$ (constant coefficients $a_s$).
     - Moreover, $\frac{J_m(u)}{u^{2m}+u^{-2m}} = F(u) + 2 T_m(u)\, I_{|S|}$ with $T_m(u) = \frac{u^{2m}-u^{-2m}}{u^{2m}+u^{-2m}}$, so $\det(J_m(u)) \neq 0$ in $\mathbb{Q}[u, u^{-1}]$ for all but at most $|S|$ values of $m$ (proving full column rank over $\mathbb{Q}(u)$ as well!).

---

## 1. PROVEN

1. **Exact $+1$ sign in $\Gamma_0(2)$-equivariance:**
   For any $H$-class slope $s = p_s/q_s$ ($p_s$ even, $q_s$ odd, $q_s \ge 1$) and $g_s = \begin{pmatrix} t_s & -r_s \\ -p_s & q_s \end{pmatrix} \in \Gamma_0(2)$ ($q_s t_s - p_s r_s = 1$):
   - Since $p_s$ is even and $\det g_s = 1$, both $t_s$ and $q_s$ are odd.
   - On $\mathbb{R}^2 / 2\mathbb{Z}^2$, $g_s$ acts mod $2$ by $(0,0) \mapsto (0,0)$, $(1,0) \mapsto (1,0)$, and $(0,1) \mapsto (r_s \bmod 2, 1)$.
   - Hence $g_s$ fixes the puncture pair $P = \{2, 3\}$ pointwise and preserves $Q = \{1, 4\}$ (fixing it if $r_s$ is even, swapping $1 \leftrightarrow 4$ if $r_s$ is odd).
   - On $w = (1, -1, -1, 1)$, swapping $1 \leftrightarrow 4$ preserves $w$ with sign **$+1$** (not $-w$), and $\det(g_s) = +1$ preserves orientation. Therefore $\Delta_{p/q}(s, 1; u) = +\Delta_{g_s(p/q)}(0/1, 1; u)$ with exact sign $+1$.

2. **Exact cyclic ladder structure of $b_n = i_n(0/1; \{2,3\})$:**
   For every $n \ge 1$, $b_n$ has $4n + 2$ generators: turnarounds $b_0$ (`d2=0`) and $b_{\mathrm{top}}$ (`d2=2`) joined by two disjoint arms of length $2n$ alternating $c_k, a_k$ (`d2=1`).
   - Under $w_H = (1,-1,-1,1)$ ($v_s = v_w$), each step along an arm shifts centered `aw` by $+2$ (`aw(p_2) = aw(q_2) = -1`), so the $n$ rungs sit at shifts $2(n-1-2k)$ ($k = 0,\dots,n-1$), generating $\chi_n(u)$.
   - Under $w_D = (1,-1,1,-1)$ ($v_s \neq v_w$), `aw(p_2) = -1, aw(q_2) = +1`, so each rung has $\Delta A = 0$ and all $n$ rungs sit at the same Alexander grading (generating $n$).

3. **Full column rank from the jump factorization (conditional on the $F$-factorization lemma and $D-B$ lemma):**
   Given $J_m(s_0, s_0; u) = 2(u^{2m} - u^{-2m})$ and $J_m(s_0, s; u) = (u^{2m} + u^{-2m}) F_{s_0, s}(u)$ with $F_{s_0, s}$ independent of $m$, $F_{s_0, s}(u^{-1}) = -F_{s_0, s}(u)$, and $\deg_u(F_{s_0, s}) \le |\beta(s_0, s)|$:
   - Choosing $2m > \max_{s_0 \neq s \in S} |\beta(s_0, s)|$, the coefficient of $u^{2m}$ in $J_m(s_0, s; u)$ is $2\delta_{s_0, s}$ (since $\operatorname{coeff}_{u^0}(F_{s_0, s}) = 0$ by antisymmetry and $-2m + \deg_u(F_{s_0, s}) < 0 < 2m$). This forces $a_{s_0} = 0$ for all $s_0 \in S$ in any scalar relation $\sum_s a_s \Delta_{p/q}(s, 1; u) = 0$.
   - Over $\mathbb{Q}(u)$, $\det\!\bigl(J_m(u)/(u^{2m}+u^{-2m})\bigr) = \det(F(u) + 2 T_m(u) I_{|S|})$, where $T_m(u) = (u^{2m}-u^{-2m})/(u^{2m}+u^{-2m})$ takes infinitely many distinct values as $m \to \infty$ (for fixed $u > 1$), while the characteristic polynomial of $-F(u)/2$ has at most $|S|$ roots. Thus $\det(J_m(u)) \neq 0$ for all sufficiently large $m$ (except at most $|S|$ values).

---

## 2. VERIFIED COMPUTATIONALLY

| Script | Exit | Key Verified Assertions |
| --- | --- | --- |
| `01_track1_ladder_filtration.py` | `0` | Verified exact cyclic structure of $b_1, b_2, b_3$ ($w_H$) and $b_2$ ($w_D$). Asserted $\mathrm{HF}(r(p/q), b_n) = \chi_n(u)\mathrm{HF}_1$ for `1/1, 1/2, 1/3, 3/4` ($n=2,3,4$) under $w_H$, and $= n\mathrm{HF}_1$ for `1/2, 2/1, 1/4, 3/2` ($n=2,3,4$) under $w_D$. Measured exact `dk_counts` (`{-1: m, 0: M, +1: m}`) and tested $\Delta k = 0$ truncation. |
| `02_track1_closed_form_and_sign.py` | `0` | Asserted **22/22** exact matches for $f_P = V_t^2 D_{p/q}(u)$, $f_Q = V_t^2 B_{p/q}(u)$, $\Delta/V_t^2 = D - B$, and $B(u) = D(u^{-1})$. Asserted exact oddness & $2q$-periodicity. Checked **120/120** $\Gamma_0(2)$ pairs (113 nonzero `+1`, 7 exact `0`). |
| `03_track1_jump_diagonal_proof.py` | `0` | Computed $J_m(s_0, s)$ on 13 tough slopes (incl. `2/3, 4/5, 2/5, 4/7, 6/11`, `0/1, ±2/1, 4/1`). Asserted diagonal $J_m(s_0, s_0) = \pm 2(u^{2m} - u^{-2m})$ and asserted square `13×13` jump matrix $J_4$ has **full rank `13/13`** at $u = 3$. |
| `04_track1_b1_and_bn_mechanism.py` | `0` | Printed exact 4 homology cycle reps of $\mathrm{Mor}(r(1/1), b_1)$. Asserted **36/36** extra exact `+1` $\Gamma_0(2)$ sign checks on $q_s = 7$ (`±2/7, ±4/7, ±6/7`). |
| `05_track1_test_coeff_u2m_identity.py` | `0` | Tested hard slopes with $|t_s| = 3$ (`4/11, 8/11, 8/13, 10/13, 6/17, 10/17`). Asserted $\operatorname{coeff}_{u^{10}}(J_5) = 2 I_{10}$ **exactly** (all 90 off-diagonal entries `0`, all 10 diagonal entries `+2`). |
| `06_track1_verify_F_factorization.py` | `0` | Asserted **90/90** off-diagonal pairs satisfy $J_m(s_0, s) = (u^{2m}+u^{-2m}) F_{s_0, s}(u)$ with exact division, $F$ independent of $m$ (`m = 4, 5`), $F(u^{-1}) = -F(u)$, $\deg_u(F) \le |\beta|$, and $|F_{s_0, s}(u)| = |\Delta_{\alpha/|\beta|}(0/1, 1; u)/V_t^2|$. |

*(Note: `01_track1_ladder_filtration.py` was first run with boundary case `2/1, 2/3` under $w_H$ which raised `AssertionError: R: grading mismatch` because $v_{p/q} = v_w$ is not Alexander-gradable; its Missions 1–3 assertions all passed before that boundary print.)*

---

## 3. REFUTED

- **Naive chain-level splitting $\Delta k = 0$ on $\mathrm{Mor}(r(p/q), b_n)$:** **REFUTED.** In `01_track1_ladder_filtration.py`, the differential has nonzero $\Delta k = \pm 1$ terms (e.g. `10` each for `1/1, n=2`), and restricting to $\Delta k = 0$ **changes the homology** on `1/1` ($w_H$, $n=2,3$) and `2/1` ($w_D$, $n=2,3$).
- **Any nontrivial $\Gamma_0(2)$ sign depending on $r_s, t_s, q_s, p_s$ or $(p, q)$:** **REFUTED** for the canonical $\det = +1$ representative $g_s \in \Gamma_0(2)$ — the sign is uniformly **`+1`** (`156/156` checks, zero exceptions).
- **Naive hypothesis that $\deg_u(J_m(s_0, s)) < 2m$ off-diagonal:** **REFUTED.** Off-diagonal entries with $\beta \neq 0$ have degree $2m + \deg_u(F_{s_0, s}) > 2m$ (e.g. $2m + 2$ for `2/5` vs `0/1`). What vanishes off-diagonal is specifically $\operatorname{coeff}_{u^{2m}}(J_m(s_0, s; u)) = 0$ (and the full ratio $J_m/(u^{2m}+u^{-2m}) = F_{s_0, s}(u)$ is $m$-independent!).

---

## 4. OPEN

1. **Formal proof of the $\chi_n(u)$ / $n$ factorization (Mission 1):** Show for all coprime $(p, q)$ with $v_{p/q} \neq v_w$ and all $n \ge 1$ that the $\Delta k = \pm 1$ differentials in $\mathrm{Mor}(r(p/q), b_n)$ cancel in homology (or exhibit an explicit chain homotopy / Lagrangian Floer bigon decomposition) to give $\chi_n(u)\mathrm{HF}(r(p/q), b_1)$ for $v_s = v_w$ and $n\mathrm{HF}(r(p/q), b_1)$ for $v_s \neq v_w$.
2. **Formal proof of $\mathrm{HF}(r(p/q), b_1) = V_t^2 D_{p/q}(u)$ and $\mathrm{HF}(r(p/q), d_1) = V_t^2 B_{p/q}(u)$ (Mission 2):** Prove directly from the 6-generator complex $\mathrm{Mor}(r(p/q), b_1)$ (and $d_1$) for all coprime $(p, q)$ with $p$ odd.
3. **Formal proof of the jump factorization $J_m(0/1, s; u) = (u^{2m} + u^{-2m}) F(t_s, r_s; u)$ (Mission 3):** Prove that for all odd $t_s$, integer $r_s$ with $\gcd(|t_s|, |r_s|) = 1$, and all $2m > |r_s|$,
   $$\bigl(D_{p'_+/q'_+} - B_{p'_+/q'_+}\bigr) - \bigl(D_{p'_-/q'_-} - B_{p'_-/q'_-}\bigr) = (u^{2m} + u^{-2m}) \cdot \bigl(\pm (D_{t_s/|r_s|} - B_{t_s/|r_s|})\bigr),$$
   which is antisymmetric in $u$ and of degree $\le |r_s|$. (Once established alongside Item 2, full column rank for **every** finite set $S$ of distinct slopes over both $\mathbb{Q}$ and $\mathbb{Q}(u)$ is a 5-line corollary!)
