"""Check whether (t+1)^4 | D(t) survives when components are grouped into
Theorem 0.9 conjugate pairs:
  1. C(1) Case II (same slope, parallel orientation v = v_w):
       T_1 = u^a d_n + u^{-a} b_n,   T_2 = u^b d_m + u^{-b} b_m
       Compare SAME = HF(T_1, T_2) vs OPP = HF(mut_z(T_1), T_2) [or r(mut_z(T_1))]
     Wait: check BOTH (a, b) = (2A, 2B) [integer t-powers] AND (a, b) with odd values [half-integer t-powers]!
     Also check r(1/0) paired with (u^a d_n + u^{-a} b_n) [w=(1,-1,-1,1)].
  2. C(2) Case A (transverse slope, v_2 = v_w):
       - det=1: i_1(0/1; {2,3}/{1,4}) vs i_1(1/0; {1,2}/{3,4}), w=(1,1,-1,-1)
       - det=2: i_1(0/1; {2,3}/{1,4}) vs i_1(2/1; {2,3}/{1,4}), w=(1,-1,-1,1)
       - det=3: i_1(0/1; {2,3}/{1,4}) vs i_1(3/1; {2,4}/{1,3}), w=(1,-1,1,-1)
  3. Lemma B (non-self-inverse X in GL_3(F_2)):
       - T_1 = u^a r_X + u^{-a} r_{X^{-1}}, T_2 = u^b r_X + u^{-b} r_{X^{-1}}
       - Parity-consistent knot-like case: a=1, b=2 divided by V_t = u + u^{-1}.
"""
from __future__ import annotations

import sympy as sp

u = sp.Symbol("u")
t = sp.Symbol("t")
d = sp.Symbol("d")


def poly_t_from_u(expr_u):
    """Substitute u^2 -> t if all exponents of u are even; otherwise return None."""
    p = sp.expand(expr_u)
    poly = sp.Poly(p, u, sp.Rational(1)) if False else p.as_poly(u, 1 / u)
    # Use sympy expand and check terms
    out = 0
    for term in sp.Add.make_args(p):
        coeff, powers = term.as_coeff_exponent(u)
        if powers % 2 != 0:
            return None
        out += coeff * t ** (powers // 2)
    return sp.expand(out)


def mult_at(expr_t, root: int) -> int:
    expr = sp.expand(expr_t)
    if expr == 0:
        return 999
    # Clear negative powers of t
    args = sp.Add.make_args(expr)
    min_e = min(arg.as_coeff_exponent(t)[1] for arg in args)
    p = sp.Poly(sp.expand(expr * t ** (-min_e)), t, domain="ZZ")
    q = sp.Poly(t - root, t, domain="ZZ")
    k = 0
    while True:
        quo, rem = sp.div(p, q, domain="ZZ")
        if rem.is_zero:
            k += 1
            p = quo
        else:
            return k


def F_nm(n: int, m: int, var):
    return sum(var ** (2 * (n + m - 1 - 2 * k)) for k in range(min(n, m)))


def check_case(label: str, diff_u_d0, diff_u_d1, div_vt: bool = False):
    v = u + u ** (-1)
    if div_vt:
        q0 = sp.simplify(diff_u_d0 / v)
        q1 = sp.simplify(diff_u_d1 / v)
    else:
        q0, q1 = sp.expand(diff_u_d0), sp.expand(diff_u_d1)
    t0 = poly_t_from_u(q0)
    t1 = poly_t_from_u(q1)
    if t0 is None or t1 is None:
        print(f"  {label}: NOT integer powers of t=u^2 (d0={q0}, d1={q1})")
        return
    tot = sp.expand(t0 + t1)
    print(
        f"  {label}: m_-1(D0)={mult_at(t0,-1)} m_-1(D1)={mult_at(t1,-1)} "
        f"| m_-1(D)={mult_at(tot,-1)} m_1(D)={mult_at(tot,1)} | D(t)={sp.factor(tot)}"
    )


def main():
    vt = u + u ** (-1)
    vt2 = sp.expand(vt ** 2)

    print("=== 1. C(1) Case II conjugate pairs: T1 = u^a d_n + u^-a b_n, T2 = u^b d_m + u^-b b_m ===")
    # HF(d_n, d_m) = vt2 * (F_nm(u) + d * F_nm(u^-1)); HF(b_n, b_m) = vt2 * (F_nm(u^-1) + d * F_nm(u)); HF(d_n, b_m) = 0.
    # Under mut_z + orientation reversal r: u^a d_n + u^-a b_n -> u^-a d_n + u^a b_n.
    # SAME - OPP in d=0: (u^a - u^-a) * (u^b F(u) - u^-b F(u^-1)) * vt2
    # SAME - OPP in d=1: (u^a - u^-a) * (u^b F(u^-1) - u^-b F(u)) * vt2
    print("  -- (a, b) = (2A, 2B) [integer t-powers A, B >= 1] --")
    for n, m, A, B in [(1, 1, 1, 0), (1, 1, 1, 1), (2, 1, 1, 0), (2, 1, 1, 1), (2, 2, 1, 1), (3, 2, 2, 1)]:
        a, b = 2 * A, 2 * B
        f_pos, f_neg = F_nm(n, m, u), F_nm(n, m, u ** (-1))
        d0 = (u ** a - u ** (-a)) * (u ** b * f_pos - u ** (-b) * f_neg) * vt2
        d1 = (u ** a - u ** (-a)) * (u ** b * f_neg - u ** (-b) * f_pos) * vt2
        check_case(f"n={n},m={m},A={A},B={B}", d0, d1, div_vt=False)

    print("  -- (a, b) odd [half-integer t-powers; check /V_t too!] --")
    for n, m, a, b, dv in [(1, 1, 1, 0, True), (1, 1, 1, 1, False), (2, 1, 1, 0, True)]:
        f_pos, f_neg = F_nm(n, m, u), F_nm(n, m, u ** (-1))
        d0 = (u ** a - u ** (-a)) * (u ** b * f_pos - u ** (-b) * f_neg) * vt2
        d1 = (u ** a - u ** (-a)) * (u ** b * f_neg - u ** (-b) * f_pos) * vt2
        check_case(f"n={n},m={m},a={a},b={b},divVt={dv}", d0, d1, div_vt=dv)

    print("\n=== 1b. C(1) Case II conjugate pair vs r(1/0): HF(r(1/0), d_m) = vt2 * F_{1,m}(u^-1) ===")
    for m, a, dv in [(1, 2, False), (2, 2, False), (1, 1, True), (2, 1, True)]:
        f_neg = F_nm(1, m, u ** (-1))
        f_pos = F_nm(1, m, u)
        # Note all in single delta=1!
        diff = (u ** a - u ** (-a)) * (f_neg - f_pos) * vt2
        check_case(f"r(1/0) vs m={m},a={a},divVt={dv}", diff, sp.Integer(0), div_vt=dv)

    print("\n=== 2. C(2) Case A conjugate pairs (single delta!) ===")
    # det=1: i_1(0/1) vs i_1(1/0) w=(1,1,-1,-1): HF(P,Q)=HF(P',Q)=u^-2 vt^3 (odd u -> knot, divide by V_t!), HF(P,Q')=HF(P',Q')=u^2 vt^3
    for a, b, dv in [(0, 2, True), (2, 2, True), (0, 1, False)]:
        diff = (u ** a + u ** (-a)) * (u ** b - u ** (-b)) * (u ** (-2) - u ** 2) * vt ** 3
        check_case(f"det=1,a={a},b={b},divVt={dv}", diff, sp.Integer(0), div_vt=dv)

    # det=2: i_1(0/1) vs i_1(2/1) w=(1,-1,-1,1): HF(P,Q)=2u^-1 vt^3, HF(P',Q')=2u vt^3, HF(P,Q')=HF(P',Q)=vt^4
    for a, b, dv in [(2, 0, False), (2, 2, False), (1, 0, True)]:
        diff = (u ** a - u ** (-a)) * (2 * (u ** (b - 1) - u ** (-(b - 1))) * vt ** 3 - (u ** b - u ** (-b)) * vt ** 4)
        check_case(f"det=2,a={a},b={b},divVt={dv}", diff, sp.Integer(0), div_vt=dv)

    # det=3: i_1(0/1) vs i_1(3/1) w=(1,-1,1,-1): Q=[2,7,9,5,1], Q'=[1,5,9,7,2] => Q-Q' = (u^2 - u^-2)*vt^2 (Wait: check sign)
    q_diff = (2 * u ** (-4) + 7 * u ** (-2) + 9 + 5 * u ** 2 + u ** 4) - (u ** (-4) + 5 * u ** (-2) + 9 + 7 * u ** 2 + 2 * u ** 4)
    assert sp.expand(q_diff - (u ** (-2) - u ** 2) * vt2) == 0
    for a, b, dv in [(0, 2, False), (2, 2, False), (0, 1, True)]:
        diff = (u ** a + u ** (-a)) * (u ** b - u ** (-b)) * q_diff
        check_case(f"det=3,a={a},b={b},divVt={dv}", diff, sp.Integer(0), div_vt=dv)

    print("\n=== 3. Lemma B: GL_3(F_2) non-self-inverse X (companion of x^3+x+1) ===")
    for a, b, dv in [(2, 2, False), (4, 2, False), (1, 2, True)]:
        diff0 = 3 * (u ** a - u ** (-a)) * (u ** b - u ** (-b))
        check_case(f"GL3_X,a={a},b={b},divVt={dv}", diff0, diff0, div_vt=dv)
    # Also parity-consistent abstract module (1+d)(u r_X + u^-1 r_{X^-1}) vs (1+d)(u^2 r_X + u^-2 r_{X^-1}):
    diff0 = 3 * (u - u ** (-1)) * (u ** 2 - u ** (-2))
    check_case("GL3_X_knot_abstract (1+d)^2", 2 * diff0, 2 * diff0, div_vt=True)


if __name__ == "__main__":
    main()
