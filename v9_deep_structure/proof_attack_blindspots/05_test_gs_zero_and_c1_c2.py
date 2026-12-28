"""Test the consequences of the Rational Closure Theorem:
    g_s(delta, u) := sum_{n >= 1} chi_n(u) * (f_{s,n}(delta, u) - f_{s,n}(delta, u^{-1})) == 0
where chi_n(u) = (u^{2n} - u^{-2n}) / (u^2 - u^{-2}) = sum_{k=0}^{n-1} u^{2(n-1-2k)}.

Wait:
1. Verify algebraically (and via Mor homology for n=1,2,3) that for ANY s, p/q with
   v_s = v_w != v_{p/q},
       HF(r(p/q), i_n(s; P)) = chi_n(u) * HF(r(p/q), i_1(s; P)).
2. Check what happens in C(1) Case II when T_1 = u^a i_1 (+) u^{-a} i_1' and
   T_2 = (u^b i_2 - chi_2(u) u^b i_1) (+) conjugate  (so g_{T_2}(u) == 0!).
   Does D(t) STILL have mult(t+1) >= 4 (even for ODD a, b)??
3. Also check C(2) Case A when T_1 = i_m(s_1) (v_{s_1} != v_w) and T_2 has g_{s_2}(u) == 0!
"""
from __future__ import annotations

import sys
from pathlib import Path

import sympy as sp

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[2]
AUDIT = ROOT / "v9_deep_structure" / "counterexamples_and_audit"
sys.path.insert(0, str(AUDIT))

from verify_transverse_det2 import build_r_pq_fixed
from test_general_slopes_and_B import build_in_pq
from verify_all_mor import compute_mor_exact_stable
from verify_lemma_B_and_det2 import check_curved_undirected

u = sp.Symbol("u", positive=True)
Vt = u + u**-1


def chi(n: int, var=u):
    return sum(var ** (2 * (n - 1 - 2 * k)) for k in range(n))


def F_nm(n: int, m: int, var=u):
    return sum(var ** (2 * (n + m - 1 - 2 * k)) for k in range(min(n, m)))


def mult_t_plus_1(expr_in_u) -> tuple[int, str]:
    e = sp.cancel(sp.expand(expr_in_u))
    if e == 0:
        return 999, "0"
    num, den = sp.fraction(e)
    # Check if den is a monomial in u
    try:
        dp = sp.Poly(den, u)
        if len(dp.terms()) != 1:
            return -2, f"NOT_LAURENT(den={den})"
        p = sp.Poly(sp.expand(e * u**100), u)
    except sp.PolynomialError:
        return -2, f"NOT_LAURENT(den={den})"
    for (deg,), c in p.terms():
        if c != 0 and deg % 2 != 0:
            return -1, f"ODD_u_POWER(deg={deg-100})"
    d = {deg // 2 - 50: int(c) for (deg,), c in p.terms() if c != 0}
    lo, hi = min(d), max(d)
    cv = [d.get(i, 0) for i in range(lo, hi + 1)]
    k = 0
    while len(cv) > 1 and sum(v * (-1) ** i for i, v in enumerate(cv)) == 0:
        q, acc = [], 0
        for v in cv[:-1]:
            acc = -acc + v
            q.append(acc)
        assert -acc + cv[-1] == 0
        cv = q
        k += 1
    return k, f"Q_red={cv}"


def exact_pair_poly(cR, dR, aR, cP, dP, aP, w, max_len=10):
    stP, dfP, _ = compute_mor_exact_stable(*cR, dR, aR, *cP, dP, aP, max_len=max_len, alex_weights=w)
    assert all(dd2 >= max_len - 2 for dd2, _ in dfP), f"dfP={dfP}"
    mR = (min(aR.values()) + max(aR.values())) / 2.0
    mP = (min(aP.values()) + max(aP.values())) / 2.0
    out = {}
    for (dd2, aw), cnt in stP.items():
        if cnt == 0:
            continue
        d = dd2 / 2.0
        a = aw - (mP - mR)
        out[d] = out.get(d, sp.Integer(0)) + sp.Integer(cnt) * u ** sp.Rational(a).limit_denominator(2)
    assert len(out) == 1
    d0 = next(iter(out))
    return d0, sp.expand(out[d0])


def main():
    print("=== 1. Verify HF(r(p/q), i_n(s; P)) == chi_n(u) * HF(r(p/q), i_1(s; P)) ===")
    w = (1, -1, 1, -1)  # v_w = (1,1) = D
    tests = [
        ((0, 1), (1, 1), 2),
        ((0, 1), (1, 1), 3),
        ((0, 1), (3, 1), 2),
        ((2, 1), (1, 1), 2),
        ((-2, 1), (1, 1), 2),
        ((2, 1), (3, 1), 2),
    ]
    for (pr, qr), (ps, qs), n in tests:
        cR = build_r_pq_fixed(pr, qr)
        dR, aR = check_curved_undirected(f"r({pr}/{qr})", *cR, w)
        _, c1 = build_in_pq(ps, qs, 1, 0)
        d1, a1 = check_curved_undirected("i1", *c1, w)
        _, cn = build_in_pq(ps, qs, n, 0)
        dn, an = check_curved_undirected(f"i{n}", *cn, w)
        dd1, f1 = exact_pair_poly(cR, dR, aR, c1, d1, a1, w)
        ddn, fn = exact_pair_poly(cR, dR, aR, cn, dn, an, w)
        ratio = sp.simplify(fn - chi(n) * f1)
        assert dd1 == ddn and ratio == 0, f"FAILED for r({pr}/{qr}) vs i_{n}({ps}/{qs}): {ratio}"
        print(f"  OK: HF(r({pr}/{qr}), i_{n}({ps}/{qs}; P)) == chi_{n}(u) * HF(r({pr}/{qr}), i_1({ps}/{qs}; P))  (delta={dd1:g})")

    print("\n=== 2. Check C(1) Case II when g_{T_2}(u) == 0:  T_2 = [u^b i_2 + chi_2(u) u^{-b} i_1] (+) conj ===")
    # Note: for a REAL tangle, coefficients must be >= 0!
    # So to satisfy g_{T_2}(u) == 0 with NONNEGATIVE coefficients:
    #   f_2(u) = u^b  =>  f_2(u) - f_2(u^-1) = u^b - u^{-b}
    #   f_1(u) = chi_2(u) * u^{-b}  =>  f_1(u) - f_1(u^-1) = -chi_2(u) * (u^b - u^{-b})
    #   CHECK: chi_2(u) * (f_2 - f_2bar) + chi_1(u) * (f_1 - f_1bar) = 0 !!
    #   AND EVERY coefficient of f_2 and f_1 is POSITIVE (+1)!
    #   Let's compute D(t) for this REALISTIC nonnegative combination paired with T_1 = u^a i_1 (+) u^{-a} i_1' !
    for label, a, b in [
        ("even (a=2, b=2)", 2, 2),
        ("even (a=2, b=4)", 2, 4),
        ("even (a=4, b=2)", 4, 2),
        ("odd  (a=1, b=1)", 1, 1),
        ("odd  (a=1, b=3)", 1, 3),
        ("odd  (a=3, b=1)", 3, 1),
    ]:
        # T_1 = u^a i_1 (+) u^{-a} i_1'
        # T_2 = (u^b i_2 + chi_2 u^{-b} i_1) (+) (u^{-b} i_2' + chi_2 u^b i_1')
        # In C(1) Case II:
        #   D(T_1, T_2) = (u^a - u^{-a}) * [ (u^b - u^{-b})(F_{1,2}(u)+F_{1,2}(u^-1))
        #                                    + chi_2(u)*(u^{-b} - u^b)(F_{1,1}(u)+F_{1,1}(u^-1)) ] * V_t^2
        F12 = F_nm(1, 2)
        F11 = F_nm(1, 1)
        bracket = (u**b - u**-b) * (
            (F12 + F12.subs(u, u**-1)) - chi(2) * (F11 + F11.subs(u, u**-1))
        )
        # Note: divide by V_t to get HFK diff (for even a,b, check both with and without Vt)
        D_full = sp.expand((u**a - u**-a) * bracket * Vt**2)
        D_div = sp.simplify(D_full / Vt)
        m_full, info_full = mult_t_plus_1(D_full)
        m_div, _ = mult_t_plus_1(D_div)
        print(f"  {label}: mult(t+1) [w/ Vt^2] = {m_full:3d}  |  [w/ Vt] = {m_div:3d}  |  {info_full}")

    print("\n=== 3. Check if C(1) Case II bracket vanishes or ALWAYS gives mult(t+1) >= 4! ===")
    # Check algebraically: F_{1,m}(u) = u^{2m} = t^m, while chi_m(u) = (t^m - t^{-m})/(t - t^{-1})!
    # Check the universal factor of (t^m + t^{-m}) - chi_m(t) * (t + t^{-1}):
    for m in range(1, 6):
        diff_m = sp.expand((u**(2*m) + u**(-2*m)) - chi(m) * (u**2 + u**(-2)))
        mult, info = mult_t_plus_1(diff_m)
        print(f"  m={m}: (t^m + t^-m) - chi_m(t)*(t + t^-1) = {sp.factor(diff_m)}  |  mult(t+1)={mult}")

    print("\n=== 4. General (n, m) check for T_1 = u^a i_n (+) conj, T_2 = u^b i_m + chi_m u^{-b} i_1 (+) conj ===")
    for n in range(1, 4):
        for m in range(2, 5):
            # Pair i_n with (i_m - chi_m i_1)
            Fnm = F_nm(n, m)
            Fn1 = F_nm(n, 1)
            br = sp.expand((Fnm + Fnm.subs(u, u**-1)) - chi(m) * (Fn1 + Fn1.subs(u, u**-1)))
            mb, _ = mult_t_plus_1(br)
            # Total with (u^a - u^-a)(u^b - u^-b) Vt^2 for a=b=1 (odd!)
            D_odd = sp.expand((u - u**-1)**2 * br * Vt**2)
            mo, _ = mult_t_plus_1(D_odd)
            # Total with a=b=2 (even!)
            D_even = sp.expand((u**2 - u**-2)**2 * br * Vt**2)
            me, _ = mult_t_plus_1(D_even)
            print(f"  (n={n}, m={m}): mult(br)={mb:3d}  |  D(odd a=b=1) mult={mo:3d}  |  D(even a=b=2) mult={me:3d}")


if __name__ == "__main__":
    main()
