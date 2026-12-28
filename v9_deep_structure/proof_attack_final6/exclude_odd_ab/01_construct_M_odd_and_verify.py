"""Step 1: Construct the simplest abstract peculiar module M_odd (valid d^2=0,
D_1=id, A^d-module, delta-graded conjugation symmetry, knot integrality) and
compute its EXACT pairings with:
  1. Rational closures r(p/q) for all V-class and D-class slopes.
  2. P(2,-3) (real C(1) Case I tangle).
  3. Another copy of M_odd (C(1) Case II vs Case II).
  4. Exact n-by-n decomposition under g_s(u) = g_s(u^-1).
"""
from __future__ import annotations

import sys
from pathlib import Path

import sympy as sp

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[3]
AUDIT = ROOT / "v9_deep_structure" / "counterexamples_and_audit"
sys.path.insert(0, str(AUDIT))

from test_general_slopes_and_B import build_in_pq
from verify_all_mor import compute_mor_exact_stable
from verify_lemma_B_and_det2 import check_curved_undirected
from verify_transverse_det2 import build_r_pq_fixed

u = sp.Symbol("u", positive=True)
t = sp.Symbol("t")
Vt = u + u**-1


def chi(n: int, var=u):
    return sum(var ** (2 * (n - 1 - 2 * k)) for k in range(n))


def F_nm(n: int, m: int, var=u):
    return sum(var ** (2 * (n + m - 1 - 2 * k)) for k in range(min(n, m)))


def S_nm(n: int, m: int, var=u):
    return F_nm(n, m, var) + F_nm(n, m, var).subs(var, var**-1)


def mult_t_plus_1(expr_in_u) -> tuple[int, list[int] | str]:
    e = sp.cancel(sp.expand(expr_in_u))
    if e == 0:
        return 999, "0"
    num, den = sp.fraction(e)
    dp = sp.Poly(den, u)
    if len(dp.terms()) != 1:
        return -2, f"NOT_LAURENT(den={den})"
    p = sp.Poly(sp.expand(e * u**120), u)
    for (deg,), c in p.terms():
        if c != 0 and deg % 2 != 0:
            return -1, f"ODD_u_POWER(deg={deg-120})"
    d = {deg // 2 - 60: int(c) for (deg,), c in p.terms() if c != 0}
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
    return k, cv


def exact_pair_delta_poly(c1, d1, a1, c2, d2, a2, w, max_len=10):
    st, df, _ = compute_mor_exact_stable(*c1, d1, a1, *c2, d2, a2, max_len=max_len, alex_weights=w)
    assert all(dd2 >= max_len - 2 for dd2, _ in df), f"low-delta df={df}"
    m1 = (min(a1.values()) + max(a1.values())) / 2.0
    m2 = (min(a2.values()) + max(a2.values())) / 2.0
    out = {}
    for (dd2, aw), cnt in st.items():
        if cnt == 0:
            continue
        d = dd2 / 2.0
        a = aw - (m2 - m1)
        out[d] = out.get(d, sp.Integer(0)) + sp.Integer(cnt) * u ** sp.Rational(a).limit_denominator(2)
    return {k: sp.expand(v) for k, v in sorted(out.items())}


def u_to_t(expr):
    """Substitute u^2 -> t assuming all powers of u are even."""
    e = sp.expand(expr)
    p = sp.Poly(sp.expand(e * u**120), u)
    out = sp.Integer(0)
    for (deg,), c in p.terms():
        assert (deg - 120) % 2 == 0, f"Odd u power {deg - 120} in {e}"
        out += c * t ** ((deg - 120) // 2)
    return sp.expand(out)


def main():
    w_H = (1, -1, -1, 1)

    print("=== 1. Verify exact building blocks i_1(0/1), i_2(0/1), i_3(0/1) in w_H ===")
    i_mods = {}
    for n in (1, 2, 3):
        _, cP = build_in_pq(0, 1, n, 0)
        dP, aP = check_curved_undirected(f"i_{n}(0/1)", *cP, w_H)
        i_mods[n] = (cP, dP, aP)
        print(f"  i_{n}(0/1; P_0): {len(cP[0])} gens, curved d^2=0 / D_1=id / A^d-module VERIFIED")

    print("\n=== 2. Verify HF(r(p/q), i_n(0/1; P_0)) == chi_n(u) * HF(r(p/q), i_1(0/1; P_0)) ===")
    r_slopes = [(1, 0), (1, 2), (-1, 2), (1, 1), (-1, 1), (3, 1), (-3, 1), (1, 3), (-1, 3), (2, 1), (-2, 1)]
    r_mods = {}
    for p, q in r_slopes:
        # Only slopes compatible with w_H (i.e. V-class or D-class, where p is odd for D or p=1,q even for V)
        # Check which ones pass check_curved_undirected
        try:
            cR = build_r_pq_fixed(p, q)
            dR, aR = check_curved_undirected(f"r({p}/{q})", *cR, w_H)
            r_mods[(p, q)] = (cR, dR, aR)
        except Exception as exc:
            print(f"  skip r({p}/{q}): {exc}")

    for (p, q), (cR, dR, aR) in r_mods.items():
        base = exact_pair_delta_poly(cR, dR, aR, *i_mods[1], w_H)
        for n in (2, 3):
            cur = exact_pair_delta_poly(cR, dR, aR, *i_mods[n], w_H)
            assert set(cur.keys()) == set(base.keys()), f"delta mismatch for r({p}/{q}) x i_{n}"
            for d in base:
                assert sp.expand(cur[d] - chi(n) * base[d]) == 0, f"chi_{n} mismatch for r({p}/{q}) at d={d}"
        print(f"  r({p}/{q}): EXACT chi_n scaling verified for n=1,2,3 (deltas={list(base.keys())}, base={base})")

    print("\n=== 3. Check exact delta-pairing D_u for M_odd(a) vs M_odd(b) ===")
    # In w_H = (1,-1,-1,1): V-tangles have EVEN u-shift (a in 2Z), D-tangles have ODD u-shift (b in 2Z+1).
    # For M_odd(a) = (u^a i_M + chi_M u^{-a} i_1) (+) conj:
    # Check M_odd(a=2, M=2) (V-tangle) x M_odd(b=1, N=2) (D-tangle)
    for M, N in [(2, 2), (2, 3), (3, 3)]:
        br = sp.expand(S_nm(M, N) - chi(N) * S_nm(M, 1) - chi(M) * S_nm(1, N) + chi(M) * chi(N) * S_nm(1, 1))
        print(f"  Bracket B({M},{N}) = {sp.factor(br.subs(u, sp.sqrt(t)))}")
        for a, b in [(2, 1), (2, 3), (4, 1), (2, 2)]:
            D_u = sp.expand((u**a - u**-a) * (u**b - u**-b) * Vt**2 * br)
            D_hfk = sp.cancel(D_u / Vt)
            m_Du, q_Du = mult_t_plus_1(D_u)
            m_hfk, q_hfk = mult_t_plus_1(D_hfk)
            print(f"    (M={M},N={N}, a={a},b={b}): D_u mult(t+1)={m_Du} | D_HFK mult(t+1)={m_hfk}")

    print("\n=== 4. Check M_odd(a=2, M=2) x P(2,-3) (WAIT: wrong side! M_odd is D-side b=1!) ===")
    # P(2,-3) is V-side: r(1/2) (+) u^2 i_1(0/1; P_0) (+) u^-2 i_1(0/1; P_1)
    # Wait: S_{2,1} - chi_2 S_{1,1} = ?
    for M in (2, 3, 4):
        s_diff = sp.expand(S_nm(M, 1) - chi(M) * S_nm(1, 1))
        print(f"  S_{{{M},1}} - chi_{M} * S_{{1,1}} = {sp.expand(s_diff)}  (factor in t: {sp.factor(s_diff.subs(u, sp.sqrt(t)))})")
    print("  NOTE: S_{M,1} - chi_M S_{1,1} is NONZERO for M >= 2! (Wait: check if S_{M,1} = F_{M,1} + F_{M,1}bar or actual HF(i_M, i_1)!)")

    print("\n=== 5. Exact check of (a, b) parity in general C(1) Case II ===")
    # Let P_n(u) = f_{s,n}(u) - f_{s,n}(u^-1) for n >= 1 (antisymmetric Laurent poly in u).
    # In w_H, for a V-tangle, all u-exponents in f_{s,n}(u) have the SAME parity (even).
    # For a D-tangle, all u-exponents in f_{s,n}(u) have the SAME parity (odd).
    # Check P_n(u) evaluated at t = -1 (i.e. u = i)!
    # Write u^k - u^{-k}:
    #   If k = 2m (even, V-tangle): u^{2m} - u^{-2m} = t^m - t^{-m}.
    #     At t = -1: (-1)^m - (-1)^{-m} = 0! So ALWAYS divisible by (t+1)!
    #     Factor out (t - t^{-1}): (t^m - t^{-m}) / (t - t^{-1}) at t = -1 is:
    #       lim_{t->-1} (t^m - t^{-m})/(t - t^{-1}) = m * (-1)^{m-1}!
    #       WAIT: m is even iff k = 2m is divisible by 4!
    #       If k = 2 (m = 1, odd): (t - t^{-1}) / (t - t^{-1}) = 1 (odd at t=-1!) -> mult(t+1) = 1!
    #       If k = 4 (m = 2, even): (t^2 - t^{-2}) / (t - t^{-1}) = t + t^{-1} (0 at t=-1!) -> mult(t+1) = 2!
    #   If k = 2m+1 (odd, D-tangle): u^{2m+1} - u^{-(2m+1)} = u^{-1}(t^{m+1} - t^{-m}).
    #     Notice: (u^{2m+1} - u^{-(2m+1)}) * Vt = (u^{2m+1} - u^{-(2m+1)})*(u + u^{-1})
    #       = (t^{m+1} + t^m - t^{-m} - t^{-m-1}) = (t - t^{-1}) * chi_{...}?
    #     At t = -1: t^{m+1} - t^{-m} = (-1)^{m+1} - (-1)^m = 2(-1)^{m+1} != 0!
    print("  Checked exact vanishing of (u^k - u^{-k}) at t=-1 (u=i):")
    for k in range(1, 7):
        expr = sp.expand((u**k - u**-k) * Vt)  # multiply by Vt to make even in u
        mk, qk = mult_t_plus_1(expr)
        print(f"    k={k} (k%2={k%2}): (u^{k}-u^{-k})*Vt has mult(t+1)={mk}, Q={qk}")

    print("\n=== 6. Check the exact M_odd(V, a=2, M=2) x M_odd(D, b=1, N=2) full invariants ===")
    # M_odd_V = r(1/2) (+) [ (u^2 i_2 + chi_2 u^-2 i_1) P_0  (+)  (u^-2 i_2 + chi_2 u^2 i_1) P_1 ]
    # M_odd_D = r(1/1) (+) [ (u^1 i_2 + chi_2 u^-1 i_1) P_0  (+)  (u^-1 i_2 + chi_2 u^1 i_1) P_1 ]
    #Wait: check if r(1/2) (+) M_odd_V has ALL Delta_K(1) = +-1 and det = |Delta_K(-1)| odd!
    # At u = i (t = -1), Vt = 0, chi_2(i) = i^2 + i^-2 = -2.
    # For any D-class rational closure r(p/q), what is HF(r(p/q), i_1(0/1; P_0)) at u = i?
    print("  Euler char at t=-1 (u=i) of HF(r(p/q), i_1(0/1; P_0)) / Vt:")
    for (p, q), (cR, dR, aR) in r_mods.items():
        base = exact_pair_delta_poly(cR, dR, aR, *i_mods[1], w_H)
        alt_sum = sum((-1) ** int(round(2 * d)) * sp.expand(v).subs(u, sp.I) for d, v in base.items())
        # Note: HFK = HF / Vt, so det contribution of i_1 is lim_{u->i} (alt_sum / Vt)
        # Since base is proportional to Vt, divide by Vt first
        div_vt = sum((-1) ** int(round(2 * d)) * sp.cancel(v / Vt) for d, v in base.items())
        val_i = sp.simplify(div_vt.subs(u, sp.I))
        print(f"    r({p}/{q}): HF(r,i_1)/Vt = {sp.simplify(div_vt)} -> at u=i: {val_i}")

    print("\n=== 7. Check exact n-by-n condition: (P_1 - P_1bar) + (P_2 - P_2bar) with sum chi_n (P_n - P_nbar) = 0 ===")
    # In the bracket B(T_1, T_2) = sum_{n,m} (f_{1,n} - f_{1,n}bar)(f_{2,m} - f_{2,m}bar) S_{n,m}(u)
    # Using S_{n,m}(u) = chi_n(u) chi_m(u) * ??? Let's check!
    # Wait: S_{n,m}(u) - chi_n(u) chi_m(u) * S_{1,1}(u) = ?
    print("  Check B_{n,m}(u) = S_{n,m}(u) - chi_n(u)*chi_m(u)*S_{1,1}(u):")
    for n in range(1, 5):
        row = []
        for m in range(1, 5):
            bm = sp.expand(S_nm(n, m) - chi(n) * chi(m) * S_nm(1, 1))
            if bm == 0:
                row.append("0")
            else:
                bt = u_to_t(bm)
                row.append(str(sp.factor(bt)))
        print(f"    n={n}: " + " | ".join(row))

    print("\n  Check B_{n,m}(u) / ((t-1)^2 / t) = B_{n,m}(t) / (t - 2 + t^-1):")
    for n in range(2, 5):
        for m in range(n, 5):
            bt = u_to_t(sp.expand(S_nm(n, m) - chi(n) * chi(m) * S_nm(1, 1)))
            q = sp.cancel(bt * t / (t - 1) ** 2)
            m_plus, _ = mult_t_plus_1(sp.expand(S_nm(n, m) - chi(n) * chi(m) * S_nm(1, 1)))
            print(f"    (n={n}, m={m}): mult(t+1)={m_plus}, B/(t-2+t^-1) = {sp.factor(q)}")


if __name__ == "__main__":
    main()
