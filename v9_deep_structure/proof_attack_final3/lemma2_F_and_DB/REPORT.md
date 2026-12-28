# Lemma 2 Report: `HF(r(p/q), b_1) = V_t^2 · D_{p/q}(u)` and the Exact `F`-Factorization Identity

**Workspace:** `v9_deep_structure/proof_attack_final3/lemma2_F_and_DB/` (no files outside this folder were modified).  
**Python:** `c:\github\paper\knotai-slice-genus-gap\.venv\Scripts\python.exe`. All verification scripts exit `0` with exact `assert` checks.

---

## Executive Summary

Using the **exact pure-integer Beatty-sequence representation** of the Alexander weights of `r(p/q)` under `w_H = (1, -1, -1, 1)` (`v_w = H`), we obtained:

1. **Exact pure-integer Beatty formula for `A_{p/q}, B_{p/q}, C_{p/q}, D_{p/q}` and `δ_{p/q} = D_{p/q} - B_{p/q}`** (`148/148` exact matches across `0 ≤ q ≤ 11`, `-15 ≤ p ≤ 15` odd, including `q = 0` and `p < 0`).
2. **Target 1 (`HF(r(p/q), b_1) = V_t^2 D_{p/q}(u)` and `HF(r(p/q), d_1) = V_t^2 B_{p/q}(u)`):**
   - **PROVEN (Euler characteristic, zero gaps):** For *every* coprime `(p, q)` with `p` odd, the `1/(1 - t^2)` pole at `t = -1` in the Poincaré–Euler series `χ(Mor(r(p/q), b_1))(t, u)` cancels identically on every idempotent, and the 2-line summation-by-parts identity `½(u - u^{-1})(A_{p/q} + C_{p/q}) = sgn(p)(D_{p/q} - B_{p/q})` yields:
     $$-\lim_{t\to -1}\chi\bigl(\mathrm{Mor}(r(p/q), b_1)\bigr) = V_t^2 D_{p/q}(u), \qquad -\lim_{t\to -1}\chi\bigl(\mathrm{Mor}(r(p/q), d_1)\bigr) = V_t^2 B_{p/q}(u).$$
   - **Remaining step for full homological proof:** Prove single-`d_2`-degree concentration `H_{d_2 ≠ d_0}(Mor(r(p/q), b_1)) = 0` (verified `14/14` in `F_2` `Mor`, incl. `1/0` and `p < 0`).
3. **Target 2 (Exact `F`-factorization identity — stronger `B`/`D` splitting discovered!):**
   - For `s = p_s/q_s` (`p_s` even, `q_s` odd), `g_s = [[t_s, -r_s], [-p_s, q_s]] ∈ Γ_0(2)` normalized with `t_s > 0` odd (`gcd(t_s, |r_s|) = 1`), and `p'_± = -2m p_s ± q_s`, `q'_± = 2m t_s ∓ r_s`:
     - **PROVEN (zero gaps):** Exact `t_s`-periodicity of `σ_i^ε` on `1 ≤ i ≤ q'_ε - 1` for **all** `2m > |r_s|`, with period `ρ_ε = (τ_1, …, τ_{t_s-1}, ε)` where `τ_a = (-1)^{⌊-a p_s / t_s⌋}` and `τ_{t_s-a} = -τ_a`.
     - **PROVEN (zero gaps):** Exact geometric-series collapse `(u - u^{-1}) δ_{p'_ε/q'_ε}(u) = u^{2m} G_ε(u) + u^{-2m} G_ε(u^{-1})` with `G_ε` strictly independent of `m`.
     - **DISCOVERED & VERIFIED SYMBOLICALLY FOR ALL `2m > |r_s|` (`117/117` `(t_s, r_s)` pairs + `45/45` direct checks + `165/165` closed-form `B` matches):**
       $$\delta_{p'_+/q'_+}(u) = u^{2m} B_{t_s/r_s}(u) - u^{-2m} D_{t_s/r_s}(u), \qquad \delta_{p'_-/q'_-}(u) = u^{2m} D_{t_s/r_s}(u) - u^{-2m} B_{t_s/r_s}(u).$$
       Subtracting gives the exact `F`-factorization identity in one line:
       $$J_m(0/1, s; u) = \delta_{p'_+/q'_+}(u) - \delta_{p'_-/q'_-}(u) = -\bigl(u^{2m} + u^{-2m}\bigr)\,\delta_{t_s/r_s}(u),$$
       so `F(t_s, r_s; u) = -δ_{t_s/r_s}(u)` is independent of `m`, antisymmetric (`F(u^{-1}) = -F(u)`), and satisfies `deg_u(F) ≤ |r_s|`.

---

## 1. PROVEN

### 1.1 Exact Pure-Integer Beatty Formula for `r(p/q)` under `w_H = (1, -1, -1, 1)`
For any coprime `(p, q)` with `p > 0` odd and `q ≥ 1`, let `y_i := ⌊(2ip - 1)/(2q)⌋` (`1 ≤ i ≤ 2q`), `σ_0 := -1`, `σ_i := (-1)^{y_i}`, and `S(k) := ∑_{i=1}^k σ_i` (`S(0) = 0`). Along the line `y = (p/q)x - 1/(2q)` in `[0, 2q] × [0, 2p]`:
- Under `w_H = (1, -1, -1, 1)`, the algebra steps are `a↔b (-1), b↔c (-1), c↔d (+1), d↔a (+1)`.
- Hence every horizontal crossing `y = j` (`0 ≤ j ≤ 2p-1`, `k_j = ⌊(2jq+1)/(2p)⌋`) has uncentered Alexander weight `2 S(k_j)`, and every vertical crossing `x = k` (`1 ≤ k ≤ 2q`) has weight `2 S(k-1) + σ_k`.
- **Shift symmetry:** `y_{i+q} = p + y_i`. Because `p` is odd, `σ_{i+q} = -σ_i`, which immediately implies:
  - `S(k + q) = S(q) - S(k)` and `S(2q) = 0`.
  - Centering shift is exactly `S(q)`.
  - `j ↦ j + p` swaps `B` (`j` even) and `D` (`j` odd) and negates `2S(k_j) - S(q)`, proving `B_{p/q}(u) = D_{p/q}(u^{-1})` and `δ_{p/q}(u^{-1}) = -δ_{p/q}(u)`.
- **Sum-by-parts formula for `δ_{p/q}`:** Grouping `j ∈ (y_i, y_{i+1}]` and using `∑_{j=a+1}^b (-1)^j = ((-1)^b - (-1)^a)/2` gives:
  $$\delta_{p/q}(u) := D_{p/q}(u) - B_{p/q}(u) = \sum_{i=0}^{q-1} \frac{\sigma_i - \sigma_{i+1}}{2}\Bigl(u^{2S(i)-S(q)} - u^{-(2S(i)-S(q))}\Bigr).$$
- **Sum-by-parts formula for `A_{p/q} + C_{p/q}`:** Since `σ_{2q} = (-1)^{2p-1} = -1 = σ_0` and `S(2q) = S(0) = 0`,
  $$(u - u^{-1})\bigl(A_{p/q}(u) + C_{p/q}(u)\bigr) = \sum_{k=1}^{2q} \sigma_k \bigl(u^{2S(k)} - u^{2S(k-1)}\bigr) u^{-S(q)} = 2\sum_{k=0}^{2q-1} \frac{\sigma_k - \sigma_{k+1}}{2} u^{2S(k)-S(q)} = 2\bigl(D_{p/q}(u) - B_{p/q}(u)\bigr).$$
  Including `p < 0` (which flips the sign of `D - B`) and `q = 0` (`A + C = 0`, `D - B = 0`):
  $$\frac{u - u^{-1}}{2}\bigl(A_{p/q}(u) + C_{p/q}(u)\bigr) = \operatorname{sgn}(p)\bigl(D_{p/q}(u) - B_{p/q}(u)\bigr).$$

### 1.2 Exact Euler Characteristic of `Mor(r(p/q), b_1)` and `Mor(r(p/q), d_1)`
In the algebra `A` (`p^4, q^4` have `L = 4`, `t^2`, and `w_H = 0`), summing over all `L ≥ 0` in `Mor(x, b_1)` yields a rational function in `(t, u)` whose `1/(1 - t^2)` pole cancels identically at `t = -1`:
- `x ∈ {a, c}`: `-(t u^2 + 1)(u^4 + u^2 + 1) / (u^3(t - 1)) → -½(u^3 - u^{-3})`
- `x = b`: `-(t^2 u^4 + t u^4 + 2t u^2 + t + 1) / (u^2(t - 1)) → -1`
- `x = d`: `-2t(u^4 + u^2 + 1) / (u^2(t - 1)) → -(u^2 + 1 + u^{-2})`

Summing over `r(p/q)` (contravariant in `x`, using `B(u^{-1}) = D(u)`, `A(u^{-1}) + C(u^{-1}) = A(u) + C(u)`, and the `d_2`-parity flip between `a, c` and `b, d` when `p < 0`):
$$-\lim_{t\to -1}\chi\bigl(\mathrm{Mor}(r(p/q), b_1)\bigr) = \frac{u^3-u^{-3}}{u-u^{-1}}(D-B) + D + (u^2+1+u^{-2})B = (u^2+2+u^{-2})D = V_t^2 D_{p/q}(u).$$
Symmetrically, `-lim_{t→-1} χ(Mor(r(p/q), d_1)) = V_t^2 B_{p/q}(u)`.

### 1.3 Exact `t_s`-Periodicity and `m`-Independence in Target 2
For `s = p_s/q_s` (`p_s` even, `q_s` odd), `g_s = [[t_s, -r_s], [-p_s, q_s]] ∈ Γ_0(2)` with `q_s t_s - p_s r_s = 1` (negating all four if needed so `t_s > 0` odd), and `p'_ε = -2m p_s + ε q_s`, `q'_ε = 2m t_s - ε r_s` (`ε ∈ {±1}`), assume `2m > |r_s|`. Then `q'_ε ≥ |r_s|(t_s - 1) + t_s ≥ t_s`, so `2q'_ε > t_s`. Using `t_s p'_ε + p_s q'_ε = ε`:
$$\frac{2i p'_ε - 1}{2q'_ε} = \frac{-i p_s}{t_s} + \frac{2ε i - t_s}{2 t_s q'_ε} \qquad (1 \le i \le q'_ε - 1).$$
- **Case `t_s ∤ i` (`i = c t_s + a`, `1 ≤ a ≤ t_s - 1`):** Since `gcd(p_s, t_s) = 1`, `dist(-i p_s/t_s, ℤ) ≥ 1/t_s`, while `|(2ε i - t_s)/(2 t_s q'_ε)| < 1/t_s`. Hence the floor equals `-c p_s + ⌊-a p_s/t_s⌋`. Since `p_s` is even, `σ_i^+ = σ_i^- = τ_a := (-1)^{⌊-a p_s/t_s⌋}`. Moreover `τ_{t_s - a} = -τ_a`, so `P_a := ∑_{j=1}^a τ_j` satisfies `P_0 = P_{t_s-1} = 0` and `P_{t_s-1-a} = P_a`.
- **Case `i = c t_s`:** Here `-i p_s/t_s = -c p_s ∈ 2ℤ` and `(2ε c - 1)/(2q'_ε)` lies in `(0, 1)` for `ε = +1` and `(-1, 0)` for `ε = -1`. Hence `σ_{c t_s}^ε = ε`.

Thus `σ_i^ε` is strictly periodic of period `t_s` with pattern `ρ_ε = (τ_1, …, τ_{t_s-1}, ε)` and period sum `ε`. Writing `q'_ε - 1 = (2m + k_{0,ε}) t_s + b_ε` (`0 ≤ b_ε ≤ t_s - 1`), `S^ε(q'_ε) = ε(2m) + C_ε` with `C_ε = ε k_{0,ε} + P_{b_ε} + 1`. Multiplying `δ_{p'_ε/q'_ε}(u)` by `(u - u^{-1})` and summing each residue class `r ∈ {1, …, t_s}` via `(u - u^{-1}) ∑_{c=0}^{n-1} u^{2ε c + E} = ε(u^{E+ε(2n-1)} - u^{E-ε})` collapses the entire sum to:
$$(u - u^{-1})\,\delta_{p'_ε/q'_ε}(u) = u^{2m} G_ε(u) + u^{-2m} G_ε(u^{-1}),$$
where `G_ε(u)` is **strictly independent of `m`**.

---

## 2. VERIFIED COMPUTATIONALLY

| Script | Exit | Key Verified Assertions |
| --- | --- | --- |
| `02_verify_beatty_and_F_proof.py` | `0` | **`148/148`** exact matches of pure-integer Beatty formula for `(B_{p/q}, D_{p/q})` (incl. `p < 0`, `q = 0`); exact sum-by-parts identity; `mid == S[q]` on all coprime `1 ≤ q ≤ 14, 1 ≤ p ≤ 15` odd. |
| `03_inspect_F_sigma.py` | `0` | Verified exact symmetric sum-by-parts formula `δ_{p/q}` and printed `σ_±` periodicity on `2/1, 2/3, 4/5, 4/11, 8/11`. |
| `04_prove_telescoping_theorem.py` | `0` | **`18/18`** exact `t_s`-periodicity checks on `σ_±`, `τ_{t_s-a} = -τ_a`, `P_{t_s-1-b} = P_b`, and periodic telescoping formula for `δ_±` (incl. `t_s = 1, 3, 5`). |
| `05_exact_closed_form_F.py` | `0` | **`27/27`** **symbolic all-`m`** proofs (using SymPy symbol `M = 2m`) that `(u^{M} + u^{-M})(u - u^{-1})` divides `A_+ - A_-` with `F(u^{-1}) = -F(u)` and `deg_u(F) ≤ |r_s|` (up to `t_s = 7, |r_s| = 13`). |
| `06_general_symbolic_F_proof.py` | `0` | Verified exact `G_ε(u)` divisibility by `(u - u^{-1})` and exact symmetry `H(u^{-1}) = +H(u)` for `H = G_+ - G_-`. |
| `07_verify_BD_splitting.py` | `0` | **`117/117`** **symbolic all-`m`** matches for `G_+ = (u - u^{-1}) B_{t_s/r_s}`, `G_- = (u - u^{-1}) D_{t_s/r_s}` (`t_s ∈ {1,3,5,7,9}`, `|r_s| ≤ 14`) + **`45/45`** direct checks against `g_s(±1/(2m))` down to tightest `2m = |r_s| + 1`. |
| `08_check_magic_closed_form.py` | `0` | **`165/165`** exact matches (`0` diffs) for the 1-line closed form `B_{t_s/r_s}(u) = u^{C_+} ∑_{a=0}^{t_s-1} u^{-2 P_a}` (`t_s ∈ {1,3,5,7,9}`, `|r_s| ≤ 20`). |
| `09_verify_piece1_piece2.py` | `0` | **`83/83`** exact matches for `Piece 1 + Piece 2 = (u - u^{-1}) u^{C_+} ∑_{a=0}^{t_s-1} u^{-2 P_a}` (note `Piece 2` cancels to `0` for `t_s = 1`, `25/83`, and contributes the mirror half for `t_s ≥ 3`). |
| `10_prove_b1_d1_mor.py` | `0` | **`14/14`** slopes (incl. `1/0`, `p < 0`) verified in exact `F_2` `Mor` to have single `d_2` degree, `HF(r(p/q), b_1) = V_t^2 D_{p/q}(u)`, and `HF(r(p/q), d_1) = V_t^2 B_{p/q}(u)`. |
| `11_euler_char_b1_proof.py` | `0` | Exact rational `χ(t, u)` computed for `a, b, c, d` against `b_1` and `d_1`, confirming removable pole at `t = -1`. |
| `12_verify_AC_DB_identity.py` | `0` | **`148/148`** exact matches for `½(u - u^{-1})(A + C) = sgn(p)(D - B)` and `-lim_{t→-1} χ = V_t^2 D` (for `b_1`) / `V_t^2 B` (for `d_1`). |

---

## 3. REFUTED

- **Naive claim `Piece 2 = 0` for all `t_s`:** **REFUTED** (`09_verify_piece1_piece2.py`: `25/83`, holds only for `t_s = 1` / special `b`). For `t_s ≥ 3`, `Piece 2` is nonzero and combines with `Piece 1` to give `(u - u^{-1}) u^{C_+} ∑_{a=0}^{t_s-1} u^{-2 P_a}`.
- **Unsigned `½(u - u^{-1})(A + C) = D - B` for `p < 0`:** **REFUTED** (`12_verify_AC_DB_identity.py`: for `-15/1`, `A + C = 2` while `D - B = -(u - u^{-1})`). The exact universal identity carries `sgn(p)`: `½(u - u^{-1})(A + C) = sgn(p)(D - B)`.

---

## 4. OPEN (Small Remaining Final Steps)

1. **Single-`d_2`-degree concentration in Target 1:** Formally prove `H_{d_2 ≠ d_0}(Mor(r(p/q), b_1)) = 0` for all coprime `(p, q)` with `p` odd (e.g., via minimal geometric intersection number `4|p|` of `r(p/q)` and `b_1` on `S^2 \ {1, 2, 3, 4}`, or a direct acyclicity proof on the 6-generator complex). Combined with our **proven** Euler characteristic (§1.2), this closes Target 1 with zero gaps.
2. **Closed-form index-relabeling line for `G_ε(u) = (u - u^{-1}) u^{C_+} ∑_{a=0}^{t_s-1} u^{-2 P_a}`:** Write out the general-`(t_s, b)` proof that `Piece 1 + Piece 2 = (u - u^{-1}) u^{C_+} ∑_{a=0}^{t_s-1} u^{-2 P_a}` (`83/83` verified symbolically) and that `u^{C_+} ∑_{a=0}^{t_s-1} u^{-2 P_a} = B_{t_s/r_s}(u)` (`165/165` verified, `0` diffs), plus `C_- = C_+ + 2`. Combined with §1.3 (already 100% proven), this closes Target 2 with zero gaps.
