"""Analytic attack on D''_delta(-1) = 0 in chi_n-combinations.

All identities are checked exactly in sympy (rational arithmetic).

Objects
-------
chi_n(t) = (t^n - t^-n)/(t - t^-1) = sum_{k=0}^{n-1} t^{n-1-2k}
         = U_{n-1}((t + t^-1)/2)                (Chebyshev U),
V_t^2    = t + 2 + t^-1 = t^-1 (t+1)^2,
P_n(t)   = f_n(u) - f_n(u^-1)   (u = t^{1/2}; f_n = coefficient of i_n at slope s),
F_{n,m}^s(t) = sum_{k=0}^{min(n,m)-1} t^{s(n+m-1-2k)} = t^{s|n-m|} chi_{min(n,m)}(t^s),
D_delta(t)  (parallel slope case v_s = v_w, sum of the two delta slices):
    D(t) = V_t^2 * sum_{n,m} P_{1,n} P_{2,m} (t^{|n-m|} + t^{-|n-m|}) chi_{min(n,m)}(t).

Checks
------
T1  Taylor data of chi_n at t = -1 (values and derivatives), Chebyshev identity.
T2  General H''(-1) formula for H = sum chi_n R_n.
T3  Palindromic reduction: D palindromic, D(-1)=0 => (t+1)^4 | D  <=>  D''(-1)=0.
T4  Even-u-shift Case II: D''(-1)=0 termwise, (t+1)^4 | D.
T5  Odd-u-shift Case II: D''(-1) = 4 Q(p1,p2), Q = sum (-1)^{n+m} min p_{1,n} p_{2,m};
    Q=0 <=> (t+1)^4 | D, else multiplicity 2.
T6  M_odd example (n=1,2, T1=T2): g_s = 0 identically, yet Q != 0 => mult 2.
T7  Linear cancellation does not imply Q=0; positive definiteness of M=(min(n,m)).
"""
from __future__ import annotations

import random
import sys

import sympy as sp

t, u, s = sp.symbols("t u s")
random.seed(20261231)


def chi(n: int, var=t) -> sp.Expr:
    return sp.expand(sum(var ** (n - 1 - 2 * k) for k in range(n)))


def A(n: int) -> int:
    return (-1) ** (n - 1) * n


def B(n: int) -> sp.Rational:
    return sp.Rational((-1) ** (n - 1) * n * (n ** 2 - 1), 3)


def C(n: int) -> int:
    return (-1) ** (n - 1) * n * (n ** 2 - 1)


def D4(n: int) -> sp.Rational:
    return sp.Rational((-1) ** (n - 1) * n * (n ** 2 - 1) * (n ** 2 + 16), 5)


def derivs(expr: sp.Expr, var, order: int = 4):
    out = []
    for r in range(order + 1):
        out.append(sp.simplify(sp.diff(expr, var, r).subs(var, -1)))
    return out


def tau(expr: sp.Expr, var) -> sp.Expr:
    return sp.expand(expr.subs(var, 1 / var))


def is_even_in_u(expr_u: sp.Expr) -> sp.Expr:
    """Convert a Laurent polynomial in u that is even in u to one in t=u^2."""
    expr_u = sp.expand(expr_u)
    expr_u = sp.expand(expr_u.subs(u, sp.sqrt(t)))
    # sp.sqrt(t)**k simplification: replace sqrt(t) powers manually
    expr_u = sp.expand(expr_u)
    assert not expr_u.has(sp.sqrt(t)), f"not even in u: {expr_u}"
    return expr_u


def to_t(expr_u: sp.Expr) -> sp.Expr:
    """Express an even-in-u Laurent polynomial in t = u^2."""
    poly = sp.Poly(sp.expand(expr_u * u ** 20), u)
    out = sp.Integer(0)
    for (k,), coeff in poly.terms():
        assert (k - 20) % 2 == 0, f"odd u-power {k-20} in {expr_u}"
        out += coeff * t ** ((k - 20) // 2)
    return sp.expand(out)


def mult_tplus1(D: sp.Expr) -> int:
    """Multiplicity of (t+1) in the Laurent polynomial D (t^0 after clearing)."""
    D = sp.expand(D * t ** 30)
    poly = sp.Poly(D, t)
    m = 0
    while poly.eval(-1) == 0:
        m += 1
        poly = sp.Poly(sp.div(poly.as_expr(), t + 1, domain=sp.QQ)[0], t)
    return m


def check(name: str, cond: bool, extra: str = ""):
    print(f"  [{'OK' if cond else 'FAIL'}] {name}{('  ' + extra) if extra else ''}")
    if not cond:
        raise AssertionError(name)


def main() -> int:
    # ---------------- T1: Taylor data of chi_n at -1 ----------------
    print("T1: Taylor data of chi_n at t = -1")
    for n in range(1, 9):
        d = derivs(chi(n), t, 4)
        check(f"chi_{n}(-1) = (-1)^(n-1) n", sp.simplify(d[0] - A(n)) == 0, f"{d[0]}")
        check(f"chi_{n}'(-1) = 0", sp.simplify(d[1]) == 0)
        check(f"chi_{n}''(-1) = (-1)^(n-1) n(n^2-1)/3", sp.simplify(d[2] - B(n)) == 0, f"{d[2]}")
        check(f"chi_{n}'''(-1) = (-1)^(n-1) n(n^2-1)", sp.simplify(d[3] - C(n)) == 0, f"{d[3]}")
        check(f"chi_{n}''''(-1) = (-1)^(n-1) n(n^2-1)(n^2+16)/5", sp.simplify(d[4] - D4(n)) == 0, f"{d[4]}")
    for n in range(1, 7):
        lhs = sp.expand(chi(n, t) - sp.chebyshevu(n - 1, (t + 1 / t) / 2))
        check(f"chi_{n} = U_{n-1}((t+t^-1)/2)", sp.simplify(lhs) == 0)
    # series at t=-1: chi_n(-1+s) = (-1)^(n-1) U_{n-1}(1 + s^2/(2(1-s)))
    for n in range(1, 7):
        lhs = sp.series(chi(n, -1 + s), s, 0, 7).removeO()
        rhs = sp.series((-1) ** (n - 1) * sp.chebyshevu(n - 1, 1 + s ** 2 / (2 * (1 - s))), s, 0, 7).removeO()
        check(f"chi_{n}(-1+s) Chebyshev series", sp.simplify(sp.expand(lhs - rhs)) == 0)

    # ---------------- T2: H''(-1) formula ----------------
    print("\nT2: H''(-1) for H = sum chi_n R_n")
    R = {n: sum(random.randint(-3, 3) * (t ** j + t ** (-j)) for j in range(0, 4)) + random.randint(-3, 3)
         for n in range(1, 5)}
    H = sp.expand(sum(chi(n) * R[n] for n in range(1, 5)))
    H2 = sp.simplify(sp.diff(H, t, 2).subs(t, -1))
    rhs = sp.simplify(sum(A(n) * (sp.diff(R[n], t, 2).subs(t, -1) + sp.Rational(n ** 2 - 1, 3) * R[n].subs(t, -1))
                         for n in range(1, 5)))
    check("H''(-1) = sum (-1)^(n-1) n [R_n''(-1) + ((n^2-1)/3) R_n(-1)]", sp.simplify(H2 - rhs) == 0, f"{H2}")

    # ---------------- T3: palindromic reduction ----------------
    print("\nT3: palindromic reduction at t = -1")
    # A palindromic Laurent polynomial has a_1 = 0 and a_3 = a_2, hence its
    # multiplicity at -1 is even; below m = 0, 2, 4, 6 (P(-1) != 0).
    pal_factors = {
        0: sp.Integer(1),
        2: t + 2 + 1 / t,
        4: (t + 2 + 1 / t) ** 2,
        6: (t + 2 + 1 / t) ** 3,
    }
    for trial in range(4):
        P = sum(random.randint(-4, 4) * (t ** j + t ** (-j)) for j in range(0, 4)) + random.randint(-4, 4)
        if P.subs(t, -1) == 0:
            P += 1
        for m in sorted(pal_factors):
            D = sp.expand(pal_factors[m] * P)
            check("palindromic", sp.simplify(tau(D, t) - D) == 0)
            d = derivs(D, t, 4)
            # palindromic: a1=0, a3=a2 (Taylor coefficients)
            check("a1 = 0", sp.simplify(d[1]) == 0)
            check("a3 = a2", sp.simplify(d[3] / 6 - d[2] / 2) == 0)
            if D.subs(t, -1) == 0:
                # (t+1)^4 | D  <=>  D''(-1) = 0
                div4 = sp.simplify(sp.rem(sp.expand(D * t ** 20), (t + 1) ** 4, t)) == 0
                check(f"m={m}: (t+1)^4|D <=> D''(-1)=0", div4 == (sp.simplify(d[2]) == 0))
                check(f"m={m}: D''(-1)=0 <=> mult>=4", (sp.simplify(d[2]) == 0) == (mult_tplus1(D) >= 4))
    # D = V_t^2 * C  =>  D''(-1) = -2 C(-1)
    for trial in range(3):
        Cpoly = sum(random.randint(-4, 4) * t ** j for j in range(-3, 4))
        D = sp.expand((t + 2 + 1 / t) * Cpoly)
        check("D=V_t^2 C: D''(-1) = -2 C(-1)",
              sp.simplify(sp.diff(D, t, 2).subs(t, -1) + 2 * Cpoly.subs(t, -1)) == 0)

    # ---------------- Case II building blocks ----------------
    def build_case2(P1, P2, nrmax, sgn=1):
        """D0, D1, total for the parallel slope; P1,P2 dict n -> expr in u (same parity each)."""
        Vt2 = (u + 1 / u) ** 2
        D0 = sp.Integer(0)
        D1 = sp.Integer(0)
        for n in range(1, nrmax + 1):
            for m in range(1, nrmax + 1):
                Fs = sum(t ** (sgn * (n + m - 1 - 2 * k)) for k in range(min(n, m)))
                Fms = sum(t ** (-sgn * (n + m - 1 - 2 * k)) for k in range(min(n, m)))
                D0 += P1[n] * P2[m] * Fs
                D1 += P1[n] * P2[m] * Fms
        D0 = sp.expand(Vt2 * D0)
        D1 = sp.expand(Vt2 * D1)
        return D0, D1, sp.expand(D0 + D1)

    def Qform(p1, p2, nmax):
        return sp.simplify(sum((-1) ** (n + m) * min(n, m) * p1[n] * p2[m]
                               for n in range(1, nmax + 1) for m in range(1, nmax + 1)))

    # ---------------- T4: even-u-shift case ----------------
    print("\nT4: even-u-shift Case II (P_n t-polynomials, p_n = 0)")
    nmax = 3
    P1e = {n: (t - 1 / t) * (sum(random.randint(-2, 2) * (t ** j + t ** (-j)) for j in range(0, 3)) + 3)
           for n in range(1, nmax + 1)}
    P2e = {n: (t - 1 / t) * (sum(random.randint(-2, 2) * (t ** j + t ** (-j)) for j in range(0, 3)) + 3)
           for n in range(1, nmax + 1)}
    D0e, D1e, Dte = build_case2(P1e, P2e, nmax)
    D0e, D1e, Dte = to_t(D0e), to_t(D1e), to_t(Dte)
    for name, D in [("D0", D0e), ("D1", D1e), ("total", Dte)]:
        check(f"even: {name}''(-1) = 0", sp.simplify(sp.diff(D, t, 2).subs(t, -1)) == 0)
        check(f"even: {name} has mult(t+1) >= 4", mult_tplus1(D) >= 4, f"mult={mult_tplus1(D)}")
    check("even: Q = 0", Qform({n: 0 for n in P1e}, {n: 0 for n in P2e}, nmax) == 0)

    # ---------------- T5: odd-u-shift case ----------------
    print("\nT5: odd-u-shift Case II (P_n = u A_n(t))")
    for trial in range(3):
        A1 = {n: sum(random.randint(-2, 2) * (t ** j + t ** (-j)) for j in range(0, 3)) + random.randint(1, 3)
              for n in range(1, nmax + 1)}
        A2 = {n: sum(random.randint(-2, 2) * (t ** j + t ** (-j)) for j in range(0, 3)) + random.randint(1, 3)
              for n in range(1, nmax + 1)}
        P1o = {n: u * A1[n] for n in A1}
        P2o = {n: u * A2[n] for n in A2}
        D0u, D1u, Dtu = build_case2(P1o, P2o, nmax)
        D0t = to_t(D0u)
        D1t = to_t(D1u)
        Dtt = to_t(Dtu)
        p1 = {n: sp.simplify(P1o[n].subs(u, sp.I).subs(t, -1)) for n in P1o}
        p2 = {n: sp.simplify(P2o[n].subs(u, sp.I).subs(t, -1)) for n in P2o}
        Q = Qform(p1, p2, nmax)
        d0pp = sp.simplify(sp.diff(D0t, t, 2).subs(t, -1))
        check("odd: D0''(-1) = 2Q", sp.simplify(d0pp - 2 * Q) == 0, f"D0''={d0pp}, 2Q={2 * Q}")
        check("odd: D1''(-1) = 2Q", sp.simplify(sp.diff(D1t, t, 2).subs(t, -1) - 2 * Q) == 0)
        check("odd: total''(-1) = 4Q", sp.simplify(sp.diff(Dtt, t, 2).subs(t, -1) - 4 * Q) == 0)
        mult = mult_tplus1(Dtt)
        check("odd: mult>=4 <=> Q=0", (mult >= 4) == (sp.simplify(Q) == 0), f"Q={Q}, mult={mult}")
        print(f"    trial {trial}: Q={Q}, mult(total)={mult}")

    # ---------------- T6: M_odd example ----------------
    print("\nT6: M_odd example: T1=T2, f_2=u, f_1=chi_2 u^-1  (g_s=0 identically)")
    P2 = {2: u - 1 / u}
    P2[1] = sp.expand(-chi(2, t) * P2[2])  # = chi_2(u^-1 - u)
    check("P_1 = chi_2(u^-1 - u)", sp.simplify(P2[1] - chi(2, t) * (1 / u - u)) == 0)
    # g_s = sum chi_n P_n = chi_1 P_1 + chi_2 P_2 = P_1 + chi_2 P_2 = 0
    gs = sp.simplify(chi(1, t) * P2[1] + chi(2, t) * P2[2])
    check("g_s = chi_1 P_1 + chi_2 P_2 = 0 identically", gs == 0)
    D0m, D1m, Dtm = build_case2(P2, P2, 2)
    D0m = to_t(D0m)
    D1m = to_t(D1m)
    Dtm = to_t(Dtm)
    p = {n: sp.simplify(P2[n].subs(u, sp.I).subs(t, -1)) for n in P2}
    check("p_1 = 4i, p_2 = 2i", sp.simplify(p[1] - 4 * sp.I) == 0 and sp.simplify(p[2] - 2 * sp.I) == 0, f"{p}")
    lin = sp.simplify(sum(A(n) * p[n] for n in p))
    check("linear cancellation sum chi_n(-1) p_n = 0", lin == 0, f"{lin}")
    Qm = Qform(p, p, 2)
    check("Q(p,p) = -8", sp.simplify(Qm + 8) == 0, f"{Qm}")
    check("total''(-1) = 4Q = -32", sp.simplify(sp.diff(Dtm, t, 2).subs(t, -1) + 32) == 0)
    check("D0''(-1) = 2Q = -16", sp.simplify(sp.diff(D0m, t, 2).subs(t, -1) + 16) == 0)
    check("total mult(t+1) = 2", mult_tplus1(Dtm) == 2)
    # positive-definite norm for T1=T2: r = (4,2), s_n = (-1)^n r_n = (-4,2); s^T M s = 8
    r = {1: 4, 2: 2}
    sn = {n: (-1) ** n * r[n] for n in r}
    norm = sum(min(n, m) * sn[n] * sn[m] for n in r for m in r)
    check("s^T M s = 8 and total''(-1) = -4 s^T M s = -32", norm == 8)
    print(f"    M_odd: p={p}, Q={Qm}, mult={mult_tplus1(Dtm)}")

    # ---------------- T7: linear vs quadratic; positivity ----------------
    print("\nT7: linear cancellation does not force Q=0; M positive definite")
    # P_n = u A_n, A_1=2, A_2=1 satisfies sum (-1)^(n-1) n p_n = 2i*1 + (-2)*1i = 0
    p_lin = {1: 2 * sp.I, 2: 1 * sp.I}
    check("linear relation holds", sp.simplify(sum(A(n) * p_lin[n] for n in p_lin)) == 0)
    Qlin = Qform(p_lin, p_lin, 2)
    check("quadratic form Q != 0", sp.simplify(Qlin) == -2, f"{Qlin}")
    # general n=1,2: linear constraint p_1 = 2 p_2; p = i(2b, b); Q = -2 b^2
    b = sp.symbols("b")
    Qb = sp.simplify(sum((-1) ** (n + m) * min(n, m) * (sp.I * sp.Integer([2, 1][n - 1]) * b)
                         * (sp.I * sp.Integer([2, 1][m - 1]) * b) for n in (1, 2) for m in (1, 2)))
    check("n=1,2: linear p=(2b,b) gives Q=-2b^2", sp.simplify(Qb + 2 * b ** 2) == 0, f"{Qb}")
    # M = (min(n,m))_{n,m=1..6} is positive definite (leading principal minors > 0)
    N = 6
    Mmat = sp.Matrix(N, N, lambda i, j: min(i + 1, j + 1))
    minors = [Mmat[:k, :k].det() for k in range(1, N + 1)]
    check("M=(min(n,m)) positive definite (all leading minors > 0)", all(mi > 0 for mi in minors), str(minors))
    # for T1=T2 with odd parts p=i r: total D''(-1) = -4 s^T M s, s_n = (-1)^n r_n
    rr = {n: random.randint(-3, 3) for n in range(1, 5)}
    ss = {n: (-1) ** n * rr[n] for n in rr}
    norm2 = sum(min(n, m) * ss[n] * ss[m] for n in rr for m in rr)
    check("s^T M s >= 0 (norm)", norm2 >= 0, f"norm={norm2}")

    # ---------------- T8: Taylor hierarchy of g_s = 0 (even case) ----------------
    print("\nT8: Taylor hierarchy of g_s = sum chi_n P_n = 0 (even case)")
    Qr = {}
    for n in range(1, 6):
        Qr[n] = sum(random.randint(-3, 3) * (t ** j + t ** (-j)) for j in range(0, 3)) + random.randint(1, 3)
    Pe = {n: sp.expand((t - 1 / t) * Qr[n]) for n in Qr}
    cn = {n: Qr[n].subs(t, -1) for n in Qr}
    en = {n: sp.diff(Qr[n], t, 2).subs(t, -1) / 2 for n in Qr}
    g = sp.expand(sum(chi(n) * Pe[n] for n in Pe))
    gser = sp.series(g.subs(t, -1 + s), s, 0, 5).removeO()
    co = [sp.expand(gser).coeff(s, r) for r in range(5)]
    check("[s^1] = 2 sum A_n c_n", sp.simplify(co[1] - 2 * sum(A(n) * cn[n] for n in cn)) == 0, str(co[1]))
    check("[s^2] = sum A_n c_n", sp.simplify(co[2] - sum(A(n) * cn[n] for n in cn)) == 0, str(co[2]))
    check("[s^3] = sum (A_n c_n + 2 A_n e_n + B_n c_n)",
          sp.simplify(co[3] - sum(A(n) * cn[n] + 2 * A(n) * en[n] + B(n) * cn[n] for n in cn)) == 0, str(co[3]))
    check("[s^4] = sum (A_n c_n + 3 A_n e_n + (B_n/2) c_n + (C_n/3) c_n)",
          sp.simplify(co[4] - sum(A(n) * cn[n] + 3 * A(n) * en[n] + B(n) * cn[n] / 2 + sp.Rational(C(n), 3) * cn[n]
                                  for n in cn)) == 0, str(co[4]))
    # a g_s = 0 example (even): P_1 = -chi_2 P_2, P_2 = t - 1/t
    P0 = {2: t - 1 / t}
    P0[1] = sp.expand(-chi(2) * P0[2])
    g0 = sp.expand(sum(chi(n) * P0[n] for n in P0))
    check("even g_s = 0 example (P_1=-chi_2 P_2)", g0 == 0)
    c0 = {1: sp.Integer(2), 2: sp.Integer(1)}      # Q_1 = -chi_2 -> c_1 = 2 ; Q_2 = 1 -> c_2 = 1
    e0 = {1: sp.Integer(1), 2: sp.Integer(0)}      # Q_1(-1+s) = 2 + s^2 + s^3 + ... ; Q_2 = 1
    check("even example: sum A_n c_n = 0", sp.simplify(sum(A(n) * c0[n] for n in c0)) == 0)
    check("even example: 2 sum A_n e_n + sum B_n c_n = 0",
          sp.simplify(2 * sum(A(n) * e0[n] for n in e0) + sum(B(n) * c0[n] for n in c0)) == 0, "2*1 + (-2)*1 = 0")
    check("even example: [s^4] = 0 automatically since C=3B", sp.simplify(C(2) - 3 * B(2)) == 0)

    print("\nALL ANALYTIC CHECKS PASS (EXIT = 0)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
