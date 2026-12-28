"""Exact symbolic check for the remaining parity/vanishing obstructions in the
peculiar-module proof attack for (t+1)^4 | D_delta(t):

1. Check C(1) Case II (v_{p/q} = v_w) for integer t-powers (a=2A, b=2B) vs
   half-integer t-powers (a, b odd): exact (t+1)-multiplicity of D_0, D_1, and
   total D, AND check whether Q_0, Q_1, Q keep a single sign!
2. Check C(2) Case A (v_2 = v_w) conjugate-pair difference for det=1,2,3:
   when does (t+1)^4 survive?
"""
from __future__ import annotations

import sympy as sp

u = sp.Symbol("u")
t = sp.Symbol("t")
Vt = u + u**-1
Vt2 = Vt**2  # = u^2 + 2 + u^-2 = t + 2 + t^-1


def F_nm(n: int, m: int, var=u):
    return sum(var ** (2 * (n + m - 1 - 2 * k)) for k in range(min(n, m)))


def mult_at_t_neg1(expr_in_u) -> tuple[int, str]:
    """Convert an expression in even powers of u (i.e. t = u^2) to a polynomial in t,
    then compute exact vanishing order at t = -1."""
    expr = sp.expand(expr_in_u)
    poly_u = sp.Poly(sp.expand(expr * u**100), u)
    # Verify all exponents of u are even
    if any(deg % 2 != 0 for (deg,) in poly_u.monoms()):
        return -1, "HALF-INTEGER_t_POWER"
    # Substitute u^2 -> t
    d = {deg // 2 - 50: coeff for (deg,), coeff in poly_u.terms()}
    if not d or all(v == 0 for v in d.values()):
        return 999, "0"
    lo, hi = min(d), max(d)
    c = [int(d.get(i, 0)) for i in range(lo, hi + 1)]
    while c and c[0] == 0:
        c.pop(0)
    while c and c[-1] == 0:
        c.pop()
    k = 0
    while len(c) > 1 and sum(v * (-1) ** i for i, v in enumerate(c)) == 0:
        q = []
        acc = 0
        for v in c[:-1]:
            acc = -acc + v
            q.append(acc)
        assert -acc + c[-1] == 0
        c = q
        k += 1
    return k, str(c)


def main():
    print("=== 1. C(1) Case II: D_0, D_1, D_total after dividing by V_t ===")
    for label, a, b, n, m in [
        ("even (a=2,b=2) (1,1)", 2, 2, 1, 1),
        ("even (a=2,b=4) (1,2)", 2, 4, 1, 2),
        ("even (a=2,b=4) (2,2)", 2, 4, 2, 2),
        ("even (a=4,b=6) (2,3)", 4, 6, 2, 3),
        ("odd  (a=1,b=1) (1,1)", 1, 1, 1, 1),
        ("odd  (a=1,b=3) (1,2)", 1, 3, 1, 2),
    ]:
        # Note: in Theorem 1.13 glueing, HFK(K) * V_t = HF(T1, T2), so divide by V_t
        D0 = sp.simplify((u**a - u**-a) * (u**b * F_nm(n, m, u) - u**-b * F_nm(n, m, u**-1)) * Vt2 / Vt)
        D1 = sp.simplify((u**a - u**-a) * (u**b * F_nm(n, m, u**-1) - u**-b * F_nm(n, m, u)) * Vt2 / Vt)
        # Note: if T2 carries V_t (i.e. g_2 = f_2 / V_t in Z[t±1]), multiply by V_t instead
        # Wait: when f_1 = u^a, f_2 = u^b * V_t, dividing by V_t leaves V_t^2!
        D0_g = sp.simplify((u**a - u**-a) * (u**b * F_nm(n, m, u) - u**-b * F_nm(n, m, u**-1)) * Vt2)
        D1_g = sp.simplify((u**a - u**-a) * (u**b * F_nm(n, m, u**-1) - u**-b * F_nm(n, m, u)) * Vt2)
        Dt_g = sp.simplify(D0_g + D1_g)
        m0, _ = mult_at_t_neg1(D0_g)
        m1, _ = mult_at_t_neg1(D1_g)
        mt, _ = mult_at_t_neg1(Dt_g)
        print(f"  {label}: D0 mult(t+1)={m0}, D1 mult(t+1)={m1}, D_total mult(t+1)={mt}")

    print("\n=== 2. Check fixed sign of Q_0, Q_1, Q_total for C(1) Case II (even a=2A, b=2B) ===")
    sign_breaks = 0
    for A in range(1, 5):
        for B in range(1, 5):
            for n in range(1, 4):
                for m in range(1, 4):
                    a, b = 2 * A, 2 * B
                    Dt = sp.expand((u**a - u**-a) * (u**b - u**-b) * (F_nm(n, m, u) + F_nm(n, m, u**-1)) * Vt2)
                    # Convert to t and divide by (t-1)^2 (t+1)^4
                    poly_u = sp.Poly(sp.expand(Dt * u**100), u)
                    d = {deg // 2 - 50: int(c) for (deg,), c in poly_u.terms()}
                    lo, hi = min(d), max(d)
                    c = [d.get(i, 0) for i in range(lo, hi + 1)]
                    for _ in range(4):
                        q, acc = [], 0
                        for v in c[:-1]:
                            acc = -acc + v
                            q.append(acc)
                        assert -acc + c[-1] == 0
                        c = q
                    for _ in range(2):
                        q, acc = [], 0
                        for v in c[:-1]:
                            acc = acc + v
                            q.append(acc)
                        assert acc + c[-1] == 0
                        c = q
                    if c[0] < 0:
                        c = [-v for v in c]
                    if not all(v >= 0 for v in c):
                        sign_breaks += 1
                        if sign_breaks <= 3:
                            print(f"  SIGN BREAK at A={A},B={B},n={n},m={m}: Q={c}")
    print(f"  Total Q_total sign breaks across 144 (A,B,n,m) cases: {sign_breaks}/144")

    print("\n=== 3. Check C(2) Case A (det=2,3) conjugate-pair difference ===")
    # det=2: diff(Q vs Q') = 2*Vt^3 - Vt^4 = Vt^3 * (2 - Vt)
    # Pair with f1 = u^a - u^{-a} (even a=2A -> (t-1)(t+1), with g1 = f1 / Vt -> (t-1)(t+1)!)
    for label, diff_q in [
        ("det=1 (u^-1 - u) Vt^3", (u**-1 - u) * Vt**3),
        ("det=2 (2 - Vt) Vt^3", (2 - Vt) * Vt**3),
        ("det=3 (u^-2 - u^2) Vt^2", (u**-2 - u**2) * Vt**2),
    ]:
        # Multiply by (u^{2A} - u^{-2A}) and divide by Vt (since HFK*Vt = HF)
        for A in (1, 2):
            expr = sp.simplify((u ** (2 * A) - u ** (-2 * A)) * diff_q / Vt)
            m, _ = mult_at_t_neg1(expr)
            print(f"  {label}, a={2*A}: mult(t+1)={m}")


if __name__ == "__main__":
    main()
