# Track B Report: `C(2) Case C` Local Proof, Cross-Slope Lift Audit, and Odd `(a, b)` in `C(1) Case II`

**Workspace:** `v9_deep_structure/proof_attack_final/track_b_casec_and_odd_ab/` (no existing files outside this folder were modified).
**Python:** `c:\github\paper\knotai-slice-genus-gap\.venv\Scripts\python.exe`. All cited scripts exited `0` (note: `03_inspect_case_c_basis.py` was an exploratory scratch script stopped by an import name mismatch and superseded by `01`, `02`, `04`, `05`).

---

## Executive Summary

1. **Target 1 (`C(2) Case C` + cross-slope lift compatibility):**
   - We proved the **exact Case I strand-grading factorization** (verified `64/64` configurations): for $v_{p/q} \neq v_w$, $P_{i_m(p/q; Q)}(u) = m V_t P_{r(p/q)}(u)$ identically for all non-axis slopes (`1/1, 2/1, 2/3, 4/1, 3/2, 4/3`), and $m V_t P_{r(p/q)}(u) + 2$ for `0/1, 1/0` (the $+2$ being the two turnback vertices $b_0, b_1$ at $A_w = 0$).
   - We wrote down the **local shared-puncture 4-quadrant $A_w$ calculation** showing why a shared puncture $z \in P_1 \cap Q$ contributes $nm(1 + 1 + u^{2w_z} + u^{-2w_z}) u^{A_2(z) - A_1(z)} = nm V_t^2 u^{A_2(z) - A_1(z)}$, independent of $\mathrm{sign}(w_z)$ and of $Q$ vs $Q'$.
   - **Honest gap:** In the algebraic `Mor` complex, the homology of `i_1(0/1; {2,3})` vs `i_1(2/1; {2,3})` (`{-4:1, -2:4, 0:6, +2:4, +4:1}`) is **not** purely length-0 (`{-2:4, 0:8, +2:4}`). Thus the identification of the local grading $A_1(z), A_2(z)$ with the rational-shadow grading $A_{r_1}(x_z), A_{r_2}(x_z)$ for **all** slopes $(s_1, s_2)$ relies on Zibrowius's immersed-curve intersection model (`arXiv:1712.05050v3`, Thm. 4.45) rather than a purely elementary length-0 `Mor` proof.
   - **Cross-slope lift compatibility ($L_{p_1/q_1} = L_{p_2/q_2}$):** **GENUINELY OPEN.** Theorem 0.9 of `arXiv:1909.04267v2` (Zibrowius, JEMS 2023) is proved **per single slope** $p/q$ (moving $p/q \mapsto 0/1$ via $\mathrm{Mod}(S^2 \setminus 4)$); Zibrowius explicitly notes on p. 6 that simultaneous compatibility of the Alexander lifts across distinct slopes is not established.

2. **Target 2 (Odd `(a, b)` in `C(1) Case II` for multi-`n` tangles with `g_s = 0`):**
   - **Negative algebraic result:** We proved that for **all** $n \in \{1,2,3,4\}$ in Case II ($v_s = v_w$), `i_n(0/1; {2,3})` has the **exact same** $A_w \bmod 2$ grading at every idempotent (`{'a': {1}, 'b': {0}, 'c': {1}}`). Therefore, $u^a i_2$ and $u^{-a} i_1$ **can** algebraically coexist in the same $A^\partial$ module parity, and multi-slope rational closure ($g_s = 0$) does **not** forbid odd $a = 1$ in $(u^a i_2 + \chi_2(u) u^{-a} i_1) \oplus \text{conj}$.
   - **Knot-closure parity subtlety:** For `w = (1,-1,-1,1)` ($v_w = H$) and `s = 0/1`, `HF(r(p/q), i_1(0/1))` has `u mod 2 = [1]` for `D`-class probes (`1/1, 3/1`) and `u mod 2 = [0]` for `V`-class probe `1/0`, while `HF(r(1/0), r(1/1)) = V_t` (`u mod 2 = [1]`). Thus unnormalized knot-rank parity alone does not kill odd `a`.
   - **Empirical check on real tangles:** **0 violations** across all tested real tangle datasets (`T_CKMC`: `4/4` hits at `mult=4`; `T_16n197566 | T_b`, `T_b+v(±1)`, `T_a | pretz(-3,5)`: `8/8` hits at `mult=4` with per-slice `{4, 6}`; `case3b_hunt`: `760/760` pairs and `1,568/1,568` active $\delta$-slices at `mult in {4, 6}`, including `48` 3-slice pairs).

---

## 1. PROVEN

1. **Idempotent $A_w$-parity invariance in Case II (`05_odd_ab_attack.py`, verified for $n = 1..4$ and analytically from `AUDIT_REPORT.md` §4.2):**
   For $b_n = i_n(0/1; \{2,3\})$ with $v_{0/1} = v_w$ ($w_2 = w_3 = s \in \{\pm 1\}$):
   - $A_w(b_0) = +2ns \equiv 0 \pmod 2$, $A_w(b_1) = -2ns \equiv 0 \pmod 2$ (idempotent `b`).
   - Top chain: $c_k = (2n - 4k + 3)s \equiv 1 \pmod 2$, $a_k = (2n - 4k + 1)s \equiv 1 \pmod 2$.
   - Bottom chain: $c_{n+j} = (-2n + 4j - 3)s \equiv 1 \pmod 2$, $a_{n+j} = (-2n + 4j - 1)s \equiv 1 \pmod 2$.
   Hence for every $n, m \ge 1$, $i_n$ and $i_m$ share identical $A_w \bmod 2$ at every idempotent, and $u^a i_n, u^{-a} i_m$ have the same parity mod 2 for every $a \in \mathbb{Z}$.

2. **Local shared-puncture 4-quadrant identity (conditional on global shadow grading $A_1(z) = A_{r_1}(x_z), A_2(z) = A_{r_2}(x_z)$):**
   In Case C ($v_1 = v_2 \neq v_w$), around a shared puncture $z \in P_1 \cap Q$ of weight $w_z \in \{\pm 1\}$, $i_n(s_1; P_1)$ splits into $n$ strands at $A_1(z) + w_z$ and $n$ strands at $A_1(z) - w_z$, and $i_m(s_2; Q)$ splits into $m$ strands at $A_2(z) + w_z$ and $m$ strands at $A_2(z) - w_z$. Summing $A_{\gamma_2} - A_{\gamma_1}$ over the 4 quadrants $(+,+), (-,-), (+,-), (-,+)$ gives:
   $$nm \cdot u^{A_2(z) - A_1(z)} \bigl(1 + 1 + u^{2w_z} + u^{-2w_z}\bigr) \;=\; nm \, V_t^2 \cdot u^{A_2(z) - A_1(z)},$$
   independent of $\mathrm{sign}(w_z)$ and therefore independent of $Q$ vs $Q'$.

---

## 2. VERIFIED COMPUTATIONALLY

### 2.1. New Track B Scripts (`.venv` Python, all `EXIT=0`)

| Script | Exit | Key Verified Facts & Assertions |
| --- | --- | --- |
| `01_case_c_local_proof_check.py` | `0` | **28/28** Case C (`v_1 = v_2 != v_w`) exact $\mathbb{F}_2$ `Mor` tests asserted: `HF(i_n, i_m) == n*m*V_t^2 * HF(r, r)`, `HF(r, i_m) == m*V_t * HF(r, r)`, and `Q == Q'`. Verified `HF(i_n(s_1; P_1), r(s_2)) == n*V_t*HF(r(s_1), r(s_2))` for `det = 2, 4, 6` (`0/1` vs `2/1, 4/1, 2/3`) across both $w = (1,-1,1,-1)$ and $w = (1,1,-1,-1)$. |
| `02_exact_case_c_cocycle_proof.py` | `0` | Computed exact `HF(r(0/1), r(p/q))` for even $p \in \{2,4,6\}$, $q \in \{1,3,5\}$. Inspected length-0 `Mor` elements at each idempotent for `0/1` vs `2/1`: length-0 gives `{-2:4, 0:8, +2:4}` (rank 16), whereas homology is `{-4:1, -2:4, 0:6, +2:4, +4:1}` (rank 16) — proving the homology classes are **not** purely length-0. |
| `04_check_cross_slope_and_strands.py` | `0` | **64/64** Case I `(slope, m, Q, w)` configurations checked (`8` slopes, `m in {1,2}`, both `Q, Q'`, both allowed `w`): `P_{i_m} - m*V_t*P_r == 0` identically for all non-axis slopes (`1/1, 2/1, 2/3, 4/1, 3/2, 4/3`), and `== 2` for `0/1, 1/0` (the two turnback vertices $b_0, b_1$). |
| `05_odd_ab_attack.py` | `0` | Asserted identical idempotent `A_w mod 2` (`{'a':{1}, 'b':{0}, 'c':{1}}`) for `i_1..i_4(0/1; {2,3})` in Case II. Computed exact `u mod 2` of `HF(r(p/q), i_1(s; P))` across `v_w in {D, H, V}` (`det = 1, 2, 3, 5`) and `HF(r(p/q), r(s))` (`det = 1, 2, 3, 4`). |

### 2.2. Real Tangle Audit (Existing JSON Results Inspected Read-Only)

| Dataset / File | Pairs / Slices | `mult(t+1)` | `delta_bad` | `Q_fixed` |
| --- | --- | --- | --- | --- |
| `T_CKMC` (`zibrowius_tests/t_ckmc_sweep_results.json`) | `4` hits (`pretz(3,-3)`, `pretz(3,-5)` × `R_y, R_z`; `simp_c = 42, 44`) | `4/4` total `mult=4`; all slices `mult=4` | `0` | `4/4` (`[4,4,4]`, `[4,4,8,4,4]`) |
| `T_16n197566 \| T_b`, `T_b+v(±1)`, `T_a \| pretz(-3,5)` (`zibrowius_tests/zibrowius_suite_results.json`) | `8` hits (`simp_c = 19..31`) | `8/8` total `mult=4`; slices in `{4, 6}` | `0` | `8/8` (all slices fixed-sign) |
| `case3b_hunt` (`README.md` / `deep_760_structure.json`) | `760` unique pairs / `1,568` active $\delta$-slices (`48` pairs have 3 active slices) | Total `{4: 742, 6: 18}`; slices `{4: 1484, 6: 84}` (**`0`** `< 4`) | `0` | `760/760` |

Note: `zibrowius_tests/t_ckmc_results.json` (self/twisted `T_CKMC` sweep) had `0` hits (`14` `D_eq_0`, `21` links, `25` skipped large, `9` `bad_pd`).

---

## 3. REFUTED

- **Purely length-0 `Mor` proof of `C(2) Case C`:** Refuted by `02_exact_case_c_cocycle_proof.py` — for `i_1(0/1; {2,3})` vs `i_1(2/1; {2,3})`, length-0 elements have $u$-profile `{-2:4, 0:8, +2:4}`, which differs from the homology profile `{-4:1, -2:4, 0:6, +2:4, +4:1}`.
- **Ruling out odd `(a, b)` via idempotent $A_w$-parity mismatch between `i_1` and `i_2`:** Refuted by `05_odd_ab_attack.py` — all `i_n` ($n = 1..4$) have identical `A_w mod 2` at every idempotent in Case II.
- **Ruling out odd `(a, b)` via unnormalized knot-rank parity of a single rational closure probe:** Refuted by `05_odd_ab_attack.py` — for `v_w = H` and `s = 0/1`, `HF(r(1/1), i_1(0/1))` has `u mod 2 = [1]` while `HF(r(1/0), i_1(0/1))` has `u mod 2 = [0]`.

---

## 4. OPEN

1. **Global grading identification for `C(2) Case C` ($v_1 = v_2 \neq v_w$):** Turning the verified 4-quadrant identity $nm V_t^2 u^{A_2(z) - A_1(z)}$ into a completely self-contained proof requires proving $A_1(z) = A_{r_1}(x_z)$ and $A_2(z) = A_{r_2}(x_z)$ across all slope pairs $(s_1, s_2)$ in Case C (e.g., via Zibrowius's curve-intersection model in `arXiv:1712.05050v3`, Thm. 4.45).
2. **Cross-slope lift compatibility ($L_{p_1/q_1} = L_{p_2/q_2}$):** Open in Zibrowius `arXiv:1909.04267v2` (Theorem 0.9 holds per single slope; p. 6 explicitly notes simultaneous multi-slope lift compatibility is not proved).
3. **Ruling out odd `(a, b)` in `C(1) Case II` for multi-`n` tangles with $g_s = 0$:** Algebraically allowed by `A_w`-parity and by $g_s = 0$, and produces `mult(t+1) = 2` for `a = b = 1`; **not observed** in any tested real tangle pair (`0/772` hits across `T_CKMC`, `T_16n197566 | T_b`, `T_a | pretz(-3,5)`, and `case3b_hunt`), but a theoretical proof forbidding odd `a` in real `HFT(T)` modules remains open.
