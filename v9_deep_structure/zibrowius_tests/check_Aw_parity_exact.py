"""Exact A_w-grading parity analysis for #1 (a = 2A) and #2 (C(2) Case A).

For any knot K = L(T1, T2), Theorem 1.13 gives:
    HFK-hat(K) ⊗ V_t  ≅  HF(HFT(mr(T1)), HFT(T2)),
where V_t = u + u^{-1} (u = t^{1/2}) has odd A_w-grading (A_w ≡ 1 mod 2),
and HFK-hat(K) has even A_w-grading (A_std = A_w / 2 ∈ Z).

Therefore, EVERY nonzero summand of HF(γ_1, γ_2) for a knot MUST lie in
odd A_w-grading:
    HF(γ_1, γ_2) ∈ u * Z[u^{±2}] = u * Z[t^{±1}].

This script checks the exact u-exponent parity mod 2 of:
  1. C(1) Case I  (v_{p/q} ≠ v_w): (1 + d) V_t^2
  2. C(1) Case II (v_{p/q} = v_w): (t + d t^{-1}) V_t^2 (for n=m=1)
  3. C(2) Case A  (v_2 = v_w) for det = 1, 2, 3 (both Q and Q'!)
  4. When paired with f_1(u) = u^a (and conjugate u^{-a}) and f_2(u) = u^b (and u^{-b}),
     which parities of (a, b) mod 2 are COMPATIBLE with a knot (u^1 mod 2)!
"""
from __future__ import annotations

import sympy as sp

u = sp.Symbol("u")
Vt = u + u**-1
Vt2 = Vt**2


def u_parities(expr) -> set[float]:
    """Return set of (exponent mod 2) for all nonzero terms of expr in u."""
    e = sp.expand(expr)
    p = sp.Poly(sp.expand(e * u**100), u)
    # Handle half-integer exponents cleanly if present
    res = set()
    for (deg,), coeff in p.terms():
        if coeff != 0:
            res.add((deg - 100) % 2)
    return res


def check_case(name: str, P_expr, Q_expr):
    pp = u_parities(P_expr)
    qp = u_parities(Q_expr)
    print(f"  {name:32s} | HF(P) u mod 2 = {sorted(pp)} | HF(Q) u mod 2 = {sorted(qp)} | same_parity={pp == qp}")


def main():
    print("=== 1. Raw u-exponent parity mod 2 of elementary pairings ===")
    check_case("C(1) Case I (v ≠ vw)", Vt2, 0)
    check_case("C(1) Case II (v = vw, 1,1)", (u**2 + u**-2) * Vt2, 0)
    # Check C(2) Case A (det = 2, 3) from AUDIT_REPORT.md Counterexample 2
    check_case("C(2) Case A det=2 (Q vs Q')", 2 * Vt**3, Vt**4)
    # det=3: Q=[2,7,9,5,1], Q'=[1,5,9,7,2] centered at degree 0 (powers of u: -2..+2 or -4..+4)
    d3_P = sum(c * u ** (2 * i - 4) for i, c in enumerate([2, 7, 9, 5, 1]))
    d3_Q = sum(c * u ** (2 * i - 4) for i, c in enumerate([1, 5, 9, 7, 2]))
    check_case("C(2) Case A det=3 (Q vs Q')", d3_P, d3_Q)

    print("\n=== 2. Knot integrality test: f1(u) * HF must lie in u * Z[u^{±2}] ===")
    print("  Suppose a curve pair has f1 = u^a ⊕ u^{-a} and f2 = u^b ⊕ u^{-b}.")
    print("  Notice u^a and u^{-a} have the SAME parity mod 2 iff 2a ∈ 2Z, i.e. a ∈ Z.")
    print("  For HFK-hat(K) ⊗ V_t to have ONLY odd u-powers (so HFK-hat(K) ∈ Z[t±1]):")
    print("    a + b + parity(HF) ≡ 1 (mod 2).")
    print("  WAIT: if a, b ∈ Z and parity(HF) ≡ 0 (mod 2), then a + b ≡ 1 (mod 2) -> ONE of a, b is ODD!")
    print("  Check the 4 cases of (a mod 2, b mod 2) when parity(HF) ≡ 0 (mod 2):")
    for a_par in (0, 1):
        for b_par in (0, 1):
            tot_par = (a_par + b_par) % 2
            ok_knot = (tot_par == 1)
            # In Z[t±1], (u^a - u^{-a})(u^b - u^{-b}) * Vt2 / Vt = (u^a - u^{-a})(u^b - u^{-b}) * Vt
            # Check mult(t+1) of D(u) / Vt!
            a = 2 if a_par == 0 else 1
            b = 2 if b_par == 0 else 1
            diff_div_vt = sp.expand((u**a - u**-a) * (u**b - u**-b) * Vt)
            par_d = u_parities(diff_div_vt)
            # Convert to t if all even
            m_str = "NOT_IN_Z[t±1]"
            if par_d == {0}:
                p = sp.Poly(sp.expand(diff_div_vt * u**40), u)
                d = {deg // 2 - 20: int(c) for (deg,), c in p.terms()}
                lo, hi = min(d), max(d)
                cv = [d.get(i, 0) for i in range(lo, hi + 1)]
                k = 0
                while len(cv) > 1 and sum(v * (-1) ** i for i, v in enumerate(cv)) == 0:
                    q, acc = [], 0
                    for v in cv[:-1]:
                        acc = -acc + v
                        q.append(acc)
                    cv = q
                    k += 1
                m_str = f"mult(t+1)={k}"
            print(f"    (a mod 2, b mod 2) = ({a_par}, {b_par}): knot_ok={str(ok_knot):5s} -> diff/Vt u_par={sorted(par_d)}, {m_str}")

    print("\n=== 3. KEY OBSERVATION: what if f2 carries a V_t factor (i.e. g2 = f2/Vt)? ===")
    print("  Then f2(u) = u^b * Vt has parity (b + 1) mod 2.")
    print("  So knot integrality a + (b + 1) + 0 ≡ 1 (mod 2)  <==>  a ≡ b (mod 2)!!")
    for a_par in (0, 1):
        for b_par in (0, 1):
            a = 2 if a_par == 0 else 1
            b = 2 if b_par == 0 else 1
            ok_knot = (a_par == b_par)
            diff_div_vt = sp.expand((u**a - u**-a) * (u**b - u**-b) * Vt2)
            par_d = u_parities(diff_div_vt)
            m_str = "NOT_IN_Z[t±1]"
            if par_d == {0}:
                p = sp.Poly(sp.expand(diff_div_vt * u**40), u)
                d = {deg // 2 - 20: int(c) for (deg,), c in p.terms()}
                lo, hi = min(d), max(d)
                cv = [d.get(i, 0) for i in range(lo, hi + 1)]
                k = 0
                while len(cv) > 1 and sum(v * (-1) ** i for i, v in enumerate(cv)) == 0:
                    q, acc = [], 0
                    for v in cv[:-1]:
                        acc = -acc + v
                        q.append(acc)
                    cv = q
                    k += 1
                m_str = f"mult(t+1)={k}"
            print(f"    (a mod 2, b mod 2) = ({a_par}, {b_par}): knot_ok={str(ok_knot):5s} -> diff/Vt u_par={sorted(par_d)}, {m_str}")


if __name__ == "__main__":
    main()
