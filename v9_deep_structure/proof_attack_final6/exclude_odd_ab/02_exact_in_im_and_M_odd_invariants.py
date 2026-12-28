"""Step 2:
1. Directly verify exact HF(i_n(0/1; P_a), i_m(0/1; P_b)) for n,m in {1,2,3}
   and a,b in {0,1} via compute_mor_exact_stable.
2. Check the EXACT pairing of M_odd_D = (u^1 i_2(0/1) + chi_2 u^-1 i_1(0/1)) (+) conj
   with the REAL tangle P(2,-3) = r(1/2) (+) u^2 i_1(0/1;P_0) (+) u^-2 i_1(0/1;P_1).
   Wait: does this give D_HFK(t) = +/- 2(t-1)^2(t+1)^2 / t^2 (mult(t+1) = 2)??
3. Test ALL known topological / Floer invariants on the full peculiar module
   M_odd_full = r(1/1) (+) M_odd_D:
     - Exact HFK-hat(N(Q(p/q) + M_odd_full)) for V-class and D-class slopes
     - Delta_K(t), Delta_K(1), det(K) = |Delta_K(-1)|, symmetry Delta(t)=Delta(t^-1)
     - Exact rank, delta-spread, u-spread (Seifert genus proxy)
     - Theorem 0.9 / chi_n(u) symmetry at ALL slopes
     - What if we check M_odd_D glued to Q(p/q) when L is a 1-comp knot vs 2-comp link?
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
    e = sp.expand(expr)
    if e == 0:
        return sp.Integer(0)
    p = sp.Poly(sp.expand(e * u**120), u)
    out = sp.Integer(0)
    for (deg,), c in p.terms():
        assert (deg - 120) % 2 == 0, f"Odd u power {deg - 120} in {e}"
        out += c * t ** ((deg - 120) // 2)
    return sp.expand(out)


def mult_t_plus_1_in_t(expr_t) -> tuple[int, list[int] | str]:
    e = sp.expand(expr_t)
    if e == 0:
        return 999, "0"
    p = sp.Poly(sp.expand(e * t**60), t)
    d = {deg - 60: int(c) for (deg,), c in p.terms() if c != 0}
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


def main():
    w_H = (1, -1, -1, 1)

    print("=== 1. EXACT HF(i_n(0/1; P_a), i_m(0/1; P_b)) directly from compute_mor_exact_stable ===")
    iP = {}
    for n in (1, 2, 3):
        for punc in (0, 1):
            _, cP = build_in_pq(0, 1, n, punc)
            dP, aP = check_curved_undirected(f"i_{n}(0/1;P{punc})", *cP, w_H)
            iP[(n, punc)] = (cP, dP, aP)

    for (n, m) in [(1, 1), (2, 1), (1, 2), (2, 2), (3, 1)]:
        dp00 = exact_pair_delta_poly(*iP[(n, 0)], *iP[(m, 0)], w_H)
        dp01 = exact_pair_delta_poly(*iP[(n, 0)], *iP[(m, 1)], w_H)
        # Compare sum over deltas with F_{n,m}(u) * Vt^2
        tot00 = sp.expand(sum(dp00.values()))
        tot01 = sp.expand(sum(dp01.values()))
        f_pred = sp.expand(F_nm(n, m) * Vt**2)
        fb_pred = sp.expand(F_nm(n, m).subs(u, u**-1) * Vt**2)
        print(f"  (n={n}, m={m}):")
        print(f"    P0 x P0: {dp00}")
        print(f"    P0 x P1: {dp01}")
        print(f"    tot00 == F_{n}{m}*Vt^2 ? {sp.expand(tot00 - f_pred) == 0}  (diff={sp.expand(tot00 - f_pred)})")
        print(f"    tot00 == F_{n}{m}bar*Vt^2 ? {sp.expand(tot00 - fb_pred) == 0}")
        print(f"    tot01 == F_{n}{m}*Vt^2 ? {sp.expand(tot01 - f_pred) == 0}")
        print(f"    tot01 == F_{n}{m}bar*Vt^2 ? {sp.expand(tot01 - fb_pred) == 0}")

    print("\n=== 2. Check ACTUAL S_{2,1} - chi_2*S_{1,1} from exact morphisms! ===")
    # Note: HF(P0, P0) vs HF(P0, P1) may have DIFFERENT delta-gradings!
    # In exact mutation: mutating T_2 swaps P0 <-> P1 on T_2!
    # So D(u) = (HF(T1, T2) - HF(T1, mut(T2)))!
    # For T1 = f1 P0 + f1bar P1 and T2 = g1 P0 + g1bar P1:
    #   HF(T1, T2) - HF(T1, mut(T2)) = (f1 - f1bar)(g1 - g1bar) * [HF(P0,P0) - HF(P0,P1)]  (since HF(P1,P1)=HF(P0,P0) and HF(P1,P0)=HF(P0,P1))
    for n in (1, 2, 3):
        for m in (1, 2):
            p00 = exact_pair_delta_poly(*iP[(n, 0)], *iP[(m, 0)], w_H)
            p01 = exact_pair_delta_poly(*iP[(n, 0)], *iP[(m, 1)], w_H)
            p11 = exact_pair_delta_poly(*iP[(n, 1)], *iP[(m, 1)], w_H)
            p10 = exact_pair_delta_poly(*iP[(n, 1)], *iP[(m, 0)], w_H)
            print(f"  Diff D_{n}{m}(d) = P00 - P01: deltas00={list(p00.keys())} deltas01={list(p01.keys())}")
            print(f"    P00==P11? {p00 == p11}  P01==P10? {p01 == p10}")
            if p00 != p11:
                print(f"    P11={p11}")
            if p01 != p10:
                print(f"    P10={p10}")

    print("\n=== 3. Check exact D_HFK(t) for P(2,-3) x M_odd_D(b=1, M=2) ===")
    # Note: In exact morphisms, check the sign/delta of HF(i_2, i_1) - chi_2 HF(i_1, i_1)!
    p21_00 = sp.expand(sum(exact_pair_delta_poly(*iP[(2, 0)], *iP[(1, 0)], w_H).values()))
    p11_00 = sp.expand(sum(exact_pair_delta_poly(*iP[(1, 0)], *iP[(1, 0)], w_H).values()))
    p21_01 = sp.expand(sum(exact_pair_delta_poly(*iP[(2, 0)], *iP[(1, 1)], w_H).values()))
    p11_01 = sp.expand(sum(exact_pair_delta_poly(*iP[(1, 0)], *iP[(1, 1)], w_H).values()))
    # Note: for T1 = (u^b i_2 + chi_2 u^-b i_1) P0 + (u^-b i_2 + chi_2 u^b i_1) P1
    # and   T2 = u^a i_1 P0 + u^-a i_1 P1:
    #   HF(T1, T2) - HF(T1, mut(T2)) =
    #     (u^a - u^-a) * [ (u^b - u^-b) * (p21_00 - p21_01) + chi_2 * (u^-b - u^b) * (p11_00 - p11_01) ]
    #   = (u^a - u^-a) * (u^b - u^-b) * [ (p21_00 - chi_2*p11_00) - (p21_01 - chi_2*p11_01) ]
    diff_00 = sp.expand(p21_00 - chi(2) * p11_00)
    diff_01 = sp.expand(p21_01 - chi(2) * p11_01)
    print(f"  p21_00 - chi_2*p11_00 = {sp.factor(diff_00)}")
    print(f"  p21_01 - chi_2*p11_01 = {sp.factor(diff_01)}")
    # Wait: compute BOTH with the SAME delta sign (d=1) AND with P01 negated (d=-1)!
    for a, b in [(2, 1), (2, 2), (2, 3), (4, 1)]:
        D_u = sp.expand((u**a - u**-a) * (u**b - u**-b) * (diff_00 - diff_01))
        D_hfk = sp.cancel(D_u / Vt)
        print(f"  a={a}, b={b}:")
        print(f"    D_u   = {sp.factor(D_u)}")
        print(f"    D_hfk = {sp.factor(D_hfk)}")
        try:
            dt = u_to_t(D_hfk)
            mk, qk = mult_t_plus_1_in_t(dt)
            print(f"    D_hfk(t) = {sp.factor(dt)}, mult(t+1) = {mk}, Q = {qk}")
        except AssertionError as exc:
            print(f"    D_hfk(t) NOT in Z[t±1]: {exc}")

    print("\n=== 4. Check full invariants of M_odd_full = r(1/1) (+) M_odd_D(b=1, M=2) ===")
    # Check Delta_K(t) and rank for all rational closures r(p/q) of M_odd_full!
    # For M_odd_D = (u^1 i_2 + chi_2 u^-1 i_1) P0 + (u^-1 i_2 + chi_2 u^1 i_1) P1:
    # Pairing with ANY rational curve r(p/q):
    #   HF(r(p/q), M_odd_D) = (u + u^-1) * chi_2(u) * 2 * HF(r(p/q), i_1(0/1; P0))
    #   -> HFK contribution = (u + u^-1) * chi_2(u) * 2 * (HF(r, i_1) / Vt)  [since HFK = HF/Vt]
    # Wait: M_odd_D is a D-tangle, so its closure with a V-slope r(1/0), r(1/2) gives a 1-comp KNOT!
    # Check Delta_K(1), det(K), symmetry, rank!
    r_V = [(1, 0), (1, 2), (-1, 2)]
    r_D = [(1, 1), (-1, 1), (3, 1), (-3, 1), (1, 3), (-1, 3)]
    cR_base = build_r_pq_fixed(1, 1)
    dR_base, aR_base = check_curved_undirected("r(1/1)", *cR_base, w_H)

    print("  1-component closures (V-slopes glued to M_odd_full = r(1/1) (+) M_odd_D):")
    for p, q in r_V:
        cR = build_r_pq_fixed(p, q)
        dR, aR = check_curved_undirected(f"r({p}/{q})", *cR, w_H)
        dp_rr = exact_pair_delta_poly(cR, dR, aR, cR_base, dR_base, aR_base, w_H)
        dp_ri = exact_pair_delta_poly(cR, dR, aR, *iP[(1, 0)], w_H)
        # Rational part: HFK_r = dp_rr / Vt (Wait: r x r has 2 gens for unknot = Vt!)
        hfk_r = {d: sp.cancel(v / Vt) for d, v in dp_rr.items()}
        # Irrational part: (u + u^-1) * chi_2 * dp_ri / Vt  (note: the factor of 2 is from P0+P1, wait check rk!)
        # Actually: HF(r, u^1 i_2 + chi_2 u^-1 i_1) = (u^1 * chi_2 + chi_2 * u^-1) * HF(r, i_1) = chi_2 * (u+u^-1) * HF(r, i_1)
        # Plus P1 conjugate gives another chi_2 * (u+u^-1) * HF(r, i_1)!
        # Total HF(r, M_odd_D) = 2 * chi_2 * (u+u^-1) * HF(r, i_1) = 2 * chi_2 * Vt * HF(r, i_1)
        # Dividing by Vt gives HFK_irr = 2 * chi_2 * HF(r, i_1) = 2 * chi_2 * Vt * (HF(r, i_1)/Vt)
        hfk_irr = {d: sp.expand(2 * chi(2) * v) for d, v in dp_ri.items()}
        rk_r = sum(int(sp.expand(v).subs(u, 1)) for v in hfk_r.values())
        rk_irr = sum(int(sp.expand(v).subs(u, 1)) for v in hfk_irr.values())
        # Compute Alexander polynomial Delta_K(t) from HFK_r + HFK_irr (putting M_odd_D in delta=0 shift)
        alex_u_r = sum((-1) ** int(round(2 * d)) * v for d, v in hfk_r.items())
        alex_u_irr = sum((-1) ** int(round(2 * d)) * v for d, v in hfk_irr.items())
        alex_t_r = u_to_t(alex_u_r)
        alex_t_irr = u_to_t(alex_u_irr)
        alex_t = sp.expand(alex_t_r + alex_t_irr)
        assert alex_t.subs(t, 1) == 1 or alex_t.subs(t, 1) == -1, f"Delta(1)={alex_t.subs(t,1)}"
        assert sp.expand(alex_t - alex_t.subs(t, t**-1)) == 0, f"Delta not sym: {alex_t}"
        det_val = abs(int(alex_t.subs(t, -1)))
        # Check max u-degree (Seifert genus proxy)
        p_tot = sp.Poly(sp.expand((sum(hfk_r.values()) + sum(hfk_irr.values())) * u**60), u)
        degs = sorted({(deg - 60) // 2 for (deg,), c in p_tot.terms() if c != 0})
        print(f"    Q({p}/{q}): rk={rk_r}+{rk_irr}={rk_r+rk_irr}, g_3>={max(abs(degs[0]), abs(degs[-1]))}, "
              f"Delta(1)={alex_t.subs(t,1)}, det={det_val}, Delta(t)={sp.expand(alex_t)}")


if __name__ == "__main__":
    main()
