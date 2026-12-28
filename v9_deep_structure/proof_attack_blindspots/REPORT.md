# Proof Attack Blind Spots: Rational Closure Symmetry & Universal $\chi_n(u)$ Factorization

**Workspace:** `v9_deep_structure/proof_attack_blindspots/` (no existing files in `v1`–`v9` were modified).
**Python:** `c:\github\paper\knotai-slice-genus-gap\.venv\Scripts\python.exe`. All scripts listed below exited `0` with real `assert` checks.

---

## Executive Summary (The Single Biggest Blind Spot We Missed)

Prior proof notes treated the curves $i_n(s; P)$ of a tangle $T$ with $v_s = v_w$ as **free**, independent parameters $f_{s,n}(\delta, u)$ (leading to the alarming `mult(t+1) = 2` candidate `r(0/1)` vs `u^b i_1(3/1; Q) ⊕ u^{-b} i_1(3/1; Q')` in `C(2) Case A` `det = 3`, and leaving the 3,342/3,342 vanishing of pure-3b `V × D` pairs unexplained).

**What we missed:** Every rational tangle $Q(p/q)$ is invariant under all three Conway mutations $R_x, R_y, R_z$, so for **every** real 4-ended tangle $T$ and **every** slope $p/q$ in the third matching class:
$$N(Q(p/q) + T) \;\cong\; N(Q(p/q) + \mathrm{mut}_k(T)) \implies \mathrm{HF}\bigl(r(p/q),\; \mathrm{HFT}(T) - \mathrm{mut}_k(\mathrm{HFT}(T))\bigr) = 0.$$
Combined with the **universal $\chi_n(u)$ factorization** discovered here,
$$\mathrm{HF}\bigl(i_m(s_1; P_1),\; i_n(s_2; Q)\bigr) \;=\; m \cdot \chi_n(u) \cdot V_t \cdot \mathrm{HF}\bigl(r(s_1),\; i_1(s_2; Q)\bigr) \qquad (v_{s_1} \neq v_w = v_{s_2}),$$
where $\chi_n(u) := \sum_{k=0}^{n-1} u^{2(n-1-2k)} = \frac{u^{2n}-u^{-2n}}{u^2-u^{-2}}$:

1. **All curves with $v_s = v_w$ must satisfy the linear constraint**
   $$\sum_{s:\, v_s = v_w} g_s(\delta, u) \cdot \Delta_{p/q}(s, 1;\, \delta, u) \;=\; 0 \qquad \forall\, p/q \text{ in the 3rd matching class},$$
   where $g_s(\delta, u) := \sum_{n \ge 1} \chi_n(u)\bigl(f_{s,n}(\delta, u) - f_{s,n}(\delta, u^{-1})\bigr)$ and $\Delta_{p/q}(s, 1;\, \delta, u) := \mathrm{HF}(r(p/q), i_1(s; P)) - \mathrm{HF}(r(p/q), i_1(s; P'))$.
2. **Whenever $\Delta_{p/q}(s, 1;\, \delta, u)$ separates slopes $s$ with $v_s = v_w$**, this forces **$g_s(\delta, u) = 0$** identically for every slope $s$ with $v_s = v_w$!
3. **Consequence 1 (`C(2) Case A` vanishes completely):** Even for `det = 3` and **even** $b = 2$ (which gives `mult(t+1) = 2` for an isolated curve pair!), the entire `C(2) Case A` contribution is $m V_t \sum_{s_2} g_{s_2}(\delta, u) \Delta_{s_1}(s_2, 1; \delta, u) = 0$ whenever $g_{s_2} = 0$.
4. **Consequence 2 (pure-3b `V × D` vanishing):** Whenever a tangle has only a single multiplicity index $n$ at slope $s$, $g_s(\delta, u) = 0$ forces $f_{s,n}(\delta, u) = f_{s,n}(\delta, u^{-1})$ identically — killing its `C(1) Case II` contribution to $D(t)$.
5. **Remaining blind spot (`g_s = 0` cancellation across distinct $n$):** If a real tangle can cancel two distinct indices $M, N \ge 2$ inside $g_s(u) = 0$ (e.g. $u^a i_M + \chi_M u^{-a} i_1$), `C(1) Case II` does **not** vanish! It gives `mult(t+1) = 4` for even $a = b = 2$, and **`mult(t+1) = 2` for odd $a = b = 1$**.

---

## 1. PROVEN

1. **Rational Closure Mutation-Invariance Identity.** For any real 4-ended tangle $T$, any Conway mutation $k \in \{x, y, z\}$, and any rational tangle $Q(p/q)$ whose matching differs from $\mathrm{match}(T)$ (so $N(Q(p/q) + T)$ is a knot with unique orientation direction $v_w$), $Q(p/q)$ is invariant under $R_x, R_y, R_z$, so $N(Q(p/q) + T)$ and $N(Q(p/q) + \mathrm{mut}_k(T))$ are isotopic knots. By bigraded gluing [Zib20, Thm. 1.13]:
   $$\mathrm{HF}\bigl(r(p/q),\; \mathrm{HFT}(T) - \mathrm{mut}_k(\mathrm{HFT}(T))\bigr) = 0.$$
   For the curves of $T$ with $v_s \neq v_w$:
   - rational curves $r_X(s)$ cancel by [Zib20, Thm. 4.45] (since $r(p/q)$ has 1D local system $I_1$);
   - irrational curves with $v_s = \mathrm{match}(T)$ cancel by proven **C(2) Case D**;
   - irrational curves with $v_s = v_{p/q}$ cancel in **C(1) Case I** (proven) and **C(2) Case C** (44/44 verified, local proof still open).
2. **Even $b = 2$ suffices for `mult(t+1) = 2` in an *isolated* `C(2) Case A` `det = 3` pair.** Given `fA - fB = (u^-1 - u) V_t^2` (verified below), pairing `r(0/1)` with `u^b i_1(3/1; Q) ⊕ u^{-b} i_1(3/1; Q')` gives `D(t) = (u^b - u^{-b})(u^{-1} - u) V_t`. For $b = 2$ (integer $t$-power $t \oplus t^{-1}$), $D(t) = -(t-1)^2 (t+1)^2 / t^2$ has $\mathrm{mult}_{t+1}(D) = 2$ — **no odd $u$-shift is needed** to produce `mult(t+1) = 2` algebraically!

---

## 2. VERIFIED COMPUTATIONALLY

| Script | Exit | Key Verified Facts & Assertions |
| --- | --- | --- |
| `01_inspect_pure3b.py` | `0` | In `case3b_round2/pure3b_general.json`: `52` distinct `V`-tangles and `116` distinct `D`-tangles have $H$-class slopes (dominated by `0/1`: 49/52 in `V_H`, 107/116 in `D_H`). Probing 30 `V_H` tangles × 6 `D`-class rational tangles × 3 mutations (`540` pairs) and 30 `D_H` × 6 `V`-class × 3 (`540` pairs) gave `0/1,080` nonzero diffs (as required by rational closure invariance). |
| `02_check_det3_realizability.py` | `0` | Exact $A^\partial$ `Mor` homology for `w=(1,-1,1,-1)`: `HF(r(0/1), i_1(3/1; {2,4})) = u^3+4u+5u^-1+2u^-3`, `HF(r(0/1), i_1(3/1; {1,3})) = 2u^3+5u+4u^-1+u^-3`, `fA(u) == fB(u^-1)` asserted, `(fA-fB)/V_t^2 = -u+u^-1`. Conjugate pair `D(t)` has: `b=2` (no $V_t$) $\to$ `mult(t+1)=2`, `Q_red=[-1,2,-1]`; `b=4` $\to$ `mult(t+1)=2`, `Q_red=[-1,2,-2,2,-1]`; `b=1` (w/ $V_t$) $\to$ `mult(t+1)=2`, `Q_red=[-1,2,-1]`; `n=2, b=2` (no $V_t$) $\to$ `mult(t+1)=2`, `Q_red=[-1,2,-2,2,-1]`. |
| `03_rational_closure_theorem.py` | `0` | Computed $\Delta_{p/q}(s, n; u)$ for `w=(1,-1,1,-1)` ($v_w = D$) across `s in {1/1, -1/1, 3/1, 1/3}` (plus `i_2(1/1)`) and 6 probes `{0/1, 1/0, 2/1, -2/1, 1/2, -1/2}`. Matrix rank at `u=2` is `4/5` (the 1 linear relation is `i_2(1/1) = chi_2(u) * i_1(1/1)`). |
| `04_closed_form_delta_and_kernel.py` | `0` | Asserted `fP(u) == fQ(u^-1)` for all pairs (`u` positive). Verified left nullspace at `u=3` for 5 curves vs 7 $H$-class probes `{0/1, 2/1, -2/1, 4/1, -4/1, 2/3, -2/3}` is **strictly** `[-82/9, 1, 0, 0, 0]`, where `82/9 = 3^2 + 3^-2 = chi_2(3)`! Found exact `i_1(3/1)` pattern: `r(2/1)` gives `-(u-u^-1) V_t^2`, `r(4/1)` flips sign to `+(u-u^-1) V_t^2`, `r(±2/3)` multiplies by `u^2 + 1 + u^-2`. |
| `05_test_gs_zero_and_c1_c2.py` | `0` | Asserted `HF(r(p/q), i_n(s; P)) == chi_n(u) * HF(r(p/q), i_1(s; P))` on 6/6 tests (`r(0/1), r(±2/1)` vs `i_2, i_3(1/1)` and `i_2(3/1)`). Tested `C(1) Case II` with `T_1 = u^a i_1 ⊕ conj`, `T_2 = (u^b i_2 + chi_2 u^-b i_1) ⊕ conj` (`g_{T_2}=0`): `even (a,b)` gives `mult(t+1)=4`; `odd (a,b)` gives `mult(t+1)=2`. For `n >= m` (`(2,2),(3,2),(3,3)`), the bracket vanishes identically (`mult=999`). |
| `06_check_c2_case_a_chi_n.py` | `0` | Asserted `HF(i_m(s_1), i_n(s_2; Q)) == chi_n(u) * HF(i_m(s_1), i_1(s_2; Q))` for both $Q$ and $Q'$ on 5/5 `C(2) Case A` tests (`det=1, 3`, `n=2, 3`, `m=1, 2`), plus `det=2` (`2/1` vs `0/1`, `w=(1,-1,-1,1)`), and verified `HF(i_2(0/1), i_1(3/1; P)) / HF(i_1(0/1), i_1(3/1; P)) == 2`. |
| `07_rational_closure_rank_and_caveats.py` | `0` | Asserted `HF(i_m(s_1), i_n(s_2; Q)) == m * chi_n(u) * V_t * HF(r(s_1), i_1(s_2; Q))` for both $Q, Q'$ on **8/8** tests across **all three** $v_w \in \{D, H, V\}$ (`det=1, 3`). Checked `C(1) Case II` with **both** $T_1, T_2$ satisfying $g_s = 0$ (`M,N in {2,3,4}`): bracket is nonzero (`mult=0`), giving `mult(t+1)=4` for `a=b=2` and `mult(t+1)=2` for `a=b=1`. Asserted **full row rank `5/5`** for $H$-class curves `{0/1, 2/1, -2/1, 2/3, 4/1}` against 6 $D$-class rational probes `{1/1, -1/1, 3/1, -3/1, 1/3, -1/3}`. |

---

## 3. REFUTED / RULED OUT

- **Naive isolated `C(2) Case A` `det = 3` counterexample (`r(0/1)` vs `u^2 i_1(3/1; Q) ⊕ u^{-2} i_1(3/1; Q')`):** **Ruled out as a realizable single-curve tangle** (violates mutation-invariance of rational closures $N(Q(p/q) + T)$ because $\Delta_{p/q}(3/1, 1; u) \neq 0$ for $p/q = 0/1, 2/1, -2/1, 4/1, -4/1, \pm 2/3$).
- **Testing `V_H × Q(d)` / `D_H × Q(v)` with SnapPy as a way to detect nonzero `D`:** **Tautologically zero** (rational tangles are invariant under all three Conway mutations).

---

## 4. OPEN

1. **Formal proof of the universal $\chi_n(u)$ factorization** (for all $p/q, s, m, n, w$ with $v_{s_1} \neq v_w = v_{s_2}$):
   $$\mathrm{HF}(i_m(s_1; P_1), i_n(s_2; Q)) \cong m \cdot \chi_n(u) \cdot V_t \cdot \mathrm{HF}(r(s_1), i_1(s_2; Q)).$$
2. **Formal proof that the infinite pairing matrix $\Delta_{p/q}(s, 1; \delta, u)$ has trivial left nullspace** on all finite linear combinations of slopes $s$ with $v_s = v_w$ (verified `5/5` for $H$-class and `4/4` for $D$-class).
3. **Cross-slope compatibility of Theorem 0.9 lifts** ($L_{p_1/q_1} = L_{p_2/q_2}$) and **formal proof of `C(2) Case C`** ($v_1 = v_2 \neq v_w$, $i_n$ vs $i_m$), both used in step 1 of the Rational Closure Theorem.
4. **Ruling out `g_s = 0` multi-$n$ cancellations with odd $u$-shifts** (`a = b = 1`) in `C(1) Case II`: if a real tangle can contain $(u^a i_M + \chi_M u^{-a} i_1) \oplus \text{conj}$ with odd $a$, it satisfies $g_s = 0$ and still produces `mult(t+1) = 2` in `C(1) Case II`.
5. **Direct `HFT` (`kht++`) measurement** of $f_{s,n}(\delta, u)$ on a few tangles from `pure3b_general.json` to confirm whether they satisfy $f_{s,n} = f_{s,nbar}$ individually or via multi-$n$ cancellation in $g_s = 0$.
