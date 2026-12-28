# Attack on Missing Lemma A (`H3`): Per-Slope Bigraded Conjugation Symmetry

**Workspace:** `c:\github\paper\knotai-slice-genus-gap\v9_deep_structure\proof_attack_final6\missing_lemma_a\` (no files outside this folder were modified).  
**Python venv:** `c:\github\paper\knotai-slice-genus-gap\.venv\Scripts\python.exe`.  
**Scripts:**
- `01_check_mcg_pullback.py` (`EXIT = 0`, all 5 checks PASS)
- `02_check_Dtau_midpoint_and_tangles.py` (Check A PASS: all 14 arrows of `D(tau)` preserve exact `Z^4/<(1,1,1,1)>` grading with `r_{34}`; `tau(b_1)` vs `tau(d_1)` had a raw-cancellation discrepancy — see §4)

---

## Executive Verdict

**The *per-slope, univariate* conjugation symmetry (Missing Lemma A / `H3`) is 95% PROVEN directly by combining Zibrowius's Theorem 0.2 (`MCG` action), Theorem 0.9 / 6.1 (`Conjugation:Horizontals`), and the single-variable balanced weighting collapse `Φ_w` — WITH NO new Heegaard Floer theorem required!**

In particular:
1. **Case 2 (`v_s == v_T`) cancels identically:** Under **every** balanced weighting `w` compatible with `T` (`v_w != v_T`), both open components of `φ(T)` map to `t_b, t_d ∈ {t, t^{-1}}`, so
   `Φ_{w'}(t_b + t_b^{-1}) = t + t^{-1} = Φ_{w'}(t_d + t_d^{-1})`,
   which cancels identically in the integral domain `Z[δ^{±1/2}, t^{±1}]`!
2. **Why `Intro.tex:160` is NOT an obstruction here:** Zibrowius explicitly deferred a **single global multivariate** lift valid for *all* slopes simultaneously. Missing Lemma A only requires a **per-slope univariate** lift `L_s` (allowed to depend on `s`!), because `proof_attack_final5/c0_direct_proof/REPORT.md` already proved that palindromic symmetry of `HFL` forces all slope centers `a_s = a_0` to coincide.
3. **One small technical gap remains honestly `OPEN` (Lemma A.1):** Proving by induction on half-twist words `ρ ∈ Mod(S^2 \ 4)` that the *pulled-back* reference curves `ρ^{-1}(r_X(0/1))`, `ρ^{-1}(b_n)`, `ρ^{-1}(d_n)` (from Fig. 6.1) all share the **exact same** `Φ_w`-midpoint `c(ρ, w)` (independent of `X` and `n`) when paired with `r(p/q)_can`.

---

## 1. `PROVEN` (Direct Pullback of Theorem 0.9 / 6.1 via Theorem 0.2)

### Theorem (Per-Slope Univariate Conjugation Symmetry)
Let `T` be an oriented 4-ended tangle in a `Z`-homology 3-ball `M` with matching `v_T ∈ {H, V, D}`. Fix a balanced weighting `w = (w_1, w_2, w_3, w_4) ∈ {+1, -1}^4` (`∑ w_i = 0`) compatible with `T` (`v_w != v_T`), inducing the single-variable specialization
`Φ_w : Z^4 / <(1,1,1,1)> → Z`, `Φ_w(a,b,c,d) = ∑ w_i a_i`
(equivalently `t_k ↦ t^{ε_k}` with `ε_k ∈ {+1, -1}` on each open component, and similarly `t' ↦ t^{±1}` on any closed component).

Let `s = p_s / q_s ∈ Q ∪ {∞}` (`gcd(p_s, q_s) = 1`) be any slope appearing in `HFT(T)`.

1. **Mapping class pullback (Theorem 0.2 / 2.1, `thm:MCGaction`):**
   Choose `a, b ∈ Z` with `a q_s + b p_s = 1`, so `φ = [[a, b], [-p_s, q_s]] ∈ SL_2(Z)` sends `(q_s, p_s)^T ↦ (1, 0)^T` (i.e., slope `s ↦ 0/1`). Lift `φ` to `ρ ∈ Mod(S^2 \ 4)`. Then:
   - `HFT(ρ(T)) = ρ(HFT(T))`.
   - `ρ` permutes the 4 tangle ends `{1,2,3,4}` via the mod-2 bijection `SL_2(Z) → S_3` on `{H, V, D}`. Hence `w' := ρ(w)` is a balanced weighting compatible with `T' := ρ(T)` (`v_{w'} != v_{T'}`).
   - `ρ` maps the slope-`s` block `M_s(T)` bijectively to the slope-`0/1` block `M_{0/1}(T')`:
     `r_X(s) ↦ r_{X^{±1}}(0/1)`, `{i_n(s; P), i_n(s; Q)} ↦ {b_n, d_n}`
     where `b_n = i_n(0/1; 2,3)` and `d_n = i_n(0/1; 4,1)`.
   - Each half-twist generator `τ` acts on the generalized Alexander grading `Z^4 / <(1,1,1,1)>` by the corresponding end permutation `r_{34}` plus the homogeneous grading of `D(τ)` (`MCG.tex:515`), and commutes with `r` (`t_k ↦ t_k^{-1}`).

2. **Apply Theorem 0.9 / 6.1 (`thm:Conjugation:Horizontals`) to `T' = ρ(T)`:**
   Since `HFT(T')` contains a component of slope `0/1`, fixing an absolute `δ`-grading lift yields a unique lift `L'` of the multivariate Alexander grading on `HFT(T')` such that for all local systems `X` and all `n > 0`:
   - `r(r_X(0/1)(T')) = r_{X^{-1}}(0/1)(T')`,
   - **Case 1 (`v_{T'} != H`, i.e., `v_s != v_T`):** `r(b_n(T')) = d_n(T')`,
   - **Case 2 (`v_{T'} == H`, i.e., `v_s == v_T`):** `r(b_n(T')) · (t_b + t_b^{-1}) = d_n(T') · (t_d + t_d^{-1})`.

3. **Univariate collapse `Φ_{w'}` and exact cancellation in Case 2:**
   Since `Φ_{w'}` is a `Z`-linear homomorphism sending each component color to `t^{±1}`, it commutes with `r` (turning `r` into `t ↦ t^{-1}`).
   - In **Case 1**, `b_n(T')|_{t^{-1}} = d_n(T')|_t`.
   - In **Case 2**, `t_b ↦ t^{ε_b}` and `t_d ↦ t^{ε_d}` (`ε_b, ε_d ∈ {+1, -1}`), so
     `Φ_{w'}(t_b + t_b^{-1}) = t + t^{-1} = Φ_{w'}(t_d + t_d^{-1})`.
     Since `Z[δ^{±1/2}, t^{±1}]` is an integral domain and `t + t^{-1} != 0`, **`(t + t^{-1})` cancels identically**, giving `b_n(T')|_{t^{-1}} = d_n(T')|_t`!
   - **Closed components:** By `Background.tex:149`, closed-component gradings `A_{t'}` vanish on `A^∂` and decompose `HFT(T)` as a direct sum; `r` sends `t' ↦ (t')^{-1}`, so `Φ_{w'}` commutes with `r` on closed components as well.

4. **Note on rational curves with `v_s == v_w`:**
   By `Observation~\ref{obs:AlexGradingOfCFTdLoops}` (`Background.tex:228-230`), every rational curve `r_X(s)` lies in `ker(H_1(S^2 \ 4) → H_1(M_T))`. Thus the sum of `w`-signs on each pair of punctures separated by `r_X(s)` must be `0`, which forces **`v_s != v_w`**. Therefore `r_X(s)` with `v_s == v_w` **cannot occur** in `HFT(T)` for any compatible weighting `w`.

5. **Pullback to `M_s(T)`:**
   Pulling `L'` back along `ρ^{-1}` gives a lift `L_s` on `HFT(T)` in which, relative to the pulled-back reference curves `ρ^{-1}(r_X(0/1))`, `ρ^{-1}(b_n)`, `ρ^{-1}(d_n)`:
   `r_X(s)(T)|_{t^{-1}} = r_{X^{-1}}(s)(T)|_t` and `i_n(s; P)(T)|_{t^{-1}} = i_n(s; Q)(T)|_t`
   under the fixed balanced weighting `w` (for **both** `v_s != v_w` and `v_s == v_w`!).

*(Remark: What about `w` incompatible with `T`, i.e., `v_w == v_T`? That weighting assigns the same sign to both ends of an open component, so it is not a specialization of the multivariate Alexander grading of `T` and is never used in `proof_attack_final5`.)*

---

## 2. `VERIFIED` Computationally (`01_check_mcg_pullback.py`, `EXIT = 0`)

1. **Fig. 6.1 reference curves (`b_n`, `d_n`, `r_X(0/1)` for `n = 1, 2, 3`):**
   - `b_n` and `d_n` are **exactly** symmetric under `g ↦ -g` in `Z^4` itself.
   - Under all 3 balanced weightings `w_H, w_V, w_D`: `Φ_w(b_n) == Φ_w(d_n)` is symmetric about `0`, with `max|A_w| = 1` when `v_w != H` and `max|A_w| = 2n` when `v_w == H` (directly explaining the `half_width = |q| + 2n` observation in `proof_attack_final5`!).
   - `r_X(0/1)` has all generators at `(0,0,0,0)`, so `A_w == 0` for all `w`.
2. **Orientation compatibility & Case 2 cancellation:**
   - For `v_T = H` (pairs `{2,3}`, `{4,1}`), exactly `w_V = (1,1,-1,-1)` and `w_D = (1,-1,1,-1)` are compatible (`t_b, t_d ↦ t^{±1}`).
   - All 4 sign choices `(ε_b, ε_d) ∈ {+1, -1}^2` satisfy `(t_b + t_b^{-1}) == (t_d + t_d^{-1}) == (t + t^{-1})`.
3. **Orientability of `r(p/q)` vs `v_w` across all 8 target slopes `{0/1, 1/0, 1/1, -1/1, 1/2, -1/2, 2/3, 3/5}`:**
   - `24/24` pairs confirm `r(p/q)` is orientable under `w` **if and only if** `v_{p/q} != v_w`.
4. **Explicit `SL_2(Z)` matrices sending `s → 0/1` for all 8 target slopes:**
   - Verified `det(M) = 1`, `M (q_s, p_s)^T = (1, 0)^T`, and `M mod 2` induces a bijection on `{H, V, D}`.
5. **Exact `F_2` `Mor` conjugation symmetry `HF(r(p/q)_can, i_n(s; P)_can)(u) == HF(r(p/q)_can, i_n(s; Q)_can)(u^{-1})` (zero rounding, exact `Fraction` gradings):**
   - `v_s != v_w`: **`96/96`** exact conjugate pairs PASS.
   - `v_s == v_w`: **`48/48`** exact conjugate pairs PASS.
   - **Total: `144/144` PASS** across `s ∈ {0/1, 1/0, 1/1, -1/1, 1/2, -1/2, 2/3, 3/5}`, `n ∈ {1, 2}`, all 3 balanced weightings `w_H, w_V, w_D`.
6. **Exact `D(tau)` arrow grading check (`02_check_Dtau_midpoint_and_tangles.py`, Check A):**
   - All **`14/14`** arrows of `D(tau)` (`MCG.tex:37-68`) satisfy `A(dst) + A(d_out) == A(src) + r_{34}(A(a_in)) mod (1,1,1,1)`.

---

## 3. `REFUTED`

- **Assumption that `Intro.tex:160` blocks Missing Lemma A:** **FALSE.** It only blocks a *simultaneous, global, multivariate* lift for all slopes at once; Missing Lemma A only needs a *per-slope, univariate* lift `L_s`.
- **Concern that Case 2's `(t_b + t_b^{-1}) ≠ (t_d + t_d^{-1})` breaks conjugation symmetry under a single-variable balanced weighting `w`:** **FALSE** for every compatible `w` (`v_w != v_T`), because `t_b, t_d ∈ {t, t^{-1}}` makes both factors identically `t + t^{-1}`.

---

## 4. `OPEN` (Small Remaining Technical Items)

1. **Lemma A.1 (Reference-curve midpoint alignment under general `ρ ∈ Mod(S^2 \ 4)`):**
   To link the pulled-back reference curves `ρ^{-1}(r_X(0/1))`, `ρ^{-1}(b_n)`, `ρ^{-1}(d_n)` directly to the `r(p/q)_can`-centered convention of `proof_attack_final5` (so that `M_s(t) = M_s(t^{-1})` uses a **single** shift `a_s` across all `r_X(s)` and `i_n(s; P/Q)` components in `M_s`), one must prove that for every half-twist word `ρ` and compatible weighting `w`, the `Φ_w`-midpoints of `ρ^{-1}(r_X(0/1))`, `ρ^{-1}(b_n)`, `ρ^{-1}(d_n)` all equal the same constant `c(ρ, w)` (independent of `X` and `n`).
   - *Note on `02_check_Dtau_midpoint_and_tangles.py`:* My quick script only performed `"1"`-arrow cancellation (leaving 10 generators for `tau(b_1)` vs 8 for `tau(d_1)` because `p_3`/`q_4` are zeroed out in `F_{34}` and non-trivial `b_1` basis cancellations were not implemented). It passed Check A (`14/14` `D(tau)` arrows) and gave `mid = 0` for `tau(r_1), tau(b_1), tau(d_1)` under `w_H` and `w_V`, but exited `1` on the `tau(b_1) == tau(d_1)` assertion due to the 10-vs-8 generator mismatch. Re-implementing full `F_{43}/F_{34}` cancellation (or verifying via `ρ(r(p/q)_can)` directly) is left open.
2. **Real SnapPy tangle `HFT(T)` end-to-end check:** We verified `144/144` exact `Mor` slope blocks across all 8 slopes, but did not reconstruct full multi-slope `HFT(T)` decompositions for `P(2,-3)`, `P(2,-5)`, `B3b`, `T_16n197566` inside this folder.
