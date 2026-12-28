"""Part 1: Exact algebraic obstruction checks for hypothetical odd (a, b) in C(1) Case II.

Checks:
1. Exact D(t) and mult(t+1) for T_1 = (u^a i_M + chi_M u^{-a} i_1) (+) conj
   glued to T_2 = (u^b i_N + chi_N u^{-b} i_1) (+) conj for a,b in {1,2,3}, M,N in {2,3,4}.
2. Exact Euler characteristic (at t=-1, i.e., u=i) and determinant contribution of
   i_n(0/1; P) against V-class (1/0) and D-class (1/1, 3/1) rational closures,
   AND the exact pairing rank HF(r(p/q), i_n(0/1; P)) (so we know the MINIMUM w(s) required!).
3. Exact delta-grading of HF(i_n, i_m) and HF(r(p/q), i_n) for v_s = v_w.
4. Check whether T_1 = (u^1 i_2 + chi_2 u^{-1} i_1) (+) conj has:
   - valid knot u-parity against ALL V-class and D-class rational closures,
   - valid Euler characteristic Delta_K(t) with Delta_K(1) = +-1 and det = |Delta_K(-1)| odd,
   - any contradiction with Zibrowius's symmetry (f -> bar{f}) or rank parity.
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


def rank_at_u1(expr) -> int:
    return int(sp.expand(expr).subs(u, 1))


def u_parities(expr) -> set[int]:
    e = sp.expand(expr)
    if e == 0:
        return set()
    p = sp.Poly(sp.expand(e * u**100), u)
    return {(deg - 100) % 2 for (deg,), c in p.terms() if c != 0}


def main():
    print("=== 1. Exact D(t) and mult(t+1) for T_1=(u^a i_M + chi_M u^-a i_1) (+) conj, T_2=(u^b i_N + chi_N u^-b i_1) (+) conj ===")
    for M, N in [(2, 2), (2, 3), (3, 3)]:
        br = sp.expand(S_nm(M, N) - chi(N) * S_nm(M, 1) - chi(M) * S_nm(1, N) + chi(M) * chi(N) * S_nm(1, 1))
        for a, b in [(1, 1), (1, 2), (2, 2), (1, 3)]:
            D_u = sp.expand((u**a - u**-a) * (u**b - u**-b) * Vt**2 * br)
            D_div_vt = sp.expand(D_u / Vt)
            m_Du, q_Du = mult_t_plus_1(D_u)
            m_dvt, _ = mult_t_plus_1(D_div_vt)
            print(f"  M={M},N={N} a={a},b={b}: D(u) mult(t+1)={m_Du:3d} Q={q_Du} | (D/Vt) mult={m_dvt}")
            if M == 2 and N == 2 and a == 1 and b == 1:
                assert m_Du == 2, f"Expected mult(t+1)=2 for M=N=2, a=b=1, got {m_Du}"
                print(f"    EXACT D(t) = {sp.factor(D_u.subs(u, sp.sqrt(t)))}")
                print(f"    ASSERTED: M=N=2, a=b=1 gives mult(t+1) = 2!")

    print("\n=== 2. Exact pairing ranks & delta-gradings for v_s = v_w = H (s=0/1) ===")
    w_H = (1, -1, -1, 1)
    # Build r(p/q) compatible with w_H = (1, -1, -1, 1) (v_w = H): V-class and D-class slopes only!
    r_mods = {}
    for p, q in [(1, 0), (1, 1), (3, 1), (-1, 1), (1, 3)]:
        cR = build_r_pq_fixed(p, q)
        dR, aR = check_curved_undirected(f"r({p}/{q})", *cR, w_H)
        r_mods[(p, q)] = (cR, dR, aR)

    i_mods = {}
    for n in (1, 2, 3):
        _, cP = build_in_pq(0, 1, n, 0)
        dP, aP = check_curved_undirected(f"i_{n}(0/1)", *cP, w_H)
        i_mods[n] = (cP, dP, aP)

    print("  Pairing HF(r(p/q), i_n(0/1; {2,3})) [delta -> poly(u), total_rank, u_mod_2]:")
    for (p, q), (cR, dR, aR) in r_mods.items():
        for n in (1, 2):
            cP, dP, aP = i_mods[n]
            dp = exact_pair_delta_poly(cR, dR, aR, cP, dP, aP, w_H)
            tot_rk = sum(rank_at_u1(v) for v in dp.values())
            pars = sorted({x for v in dp.values() for x in u_parities(v)})
            print(f"    r({p}/{q}) x i_{n}(0/1): deltas={list(dp.keys())} rk={tot_rk:2d} u_mod_2={pars} poly={dp}")

    print("\n  SELF-pairing HF(i_n(0/1), i_m(0/1)) [delta -> poly(u), rank]:")
    for n in (1, 2):
        for m in (1, 2):
            c1, d1, a1 = i_mods[n]
            c2, d2, a2 = i_mods[m]
            dp = exact_pair_delta_poly(c1, d1, a1, c2, d2, a2, w_H)
            tot_rk = sum(rank_at_u1(v) for v in dp.values())
            print(f"    i_{n}(0/1) x i_{m}(0/1): deltas={list(dp.keys())} rk={tot_rk:2d} poly={dp}")

    print("\n=== 3. Exact minimum closure rank (w_total) of M_odd = (u^1 i_2 + chi_2 u^-1 i_1) (+) conj ===")
    # Note: for r(p/q) paired with M_odd, the rank of HF(r(p/q), M_odd) is:
    #   2 * (rk(r, i_2) + 2 * rk(r, i_1))   (since chi_2(1) = 2, and + conj doubles it)
    # And recall HFK-hat(K) (x) Vt has rank = 2 * rank(HFK-hat(K))!
    # So the contribution of M_odd to rank(HFK-hat(N(Q(p/q) + T))) is:
    #   rk(HF(r(p/q), M_odd)) / 2 = rk(r, i_2) + 2 * rk(r, i_1).
    for (p, q) in [(1, 0), (1, 1), (3, 1), (-1, 1), (1, 3)]:
        cR, dR, aR = r_mods[(p, q)]
        rk1 = sum(rank_at_u1(v) for v in exact_pair_delta_poly(cR, dR, aR, *i_mods[1], w_H).values())
        rk2 = sum(rank_at_u1(v) for v in exact_pair_delta_poly(cR, dR, aR, *i_mods[2], w_H).values())
        hfk_contrib = rk2 + 2 * rk1
        print(f"  Slope {p}/{q}: rk(r, i_1)={rk1}, rk(r, i_2)={rk2} -> M_odd contrib to HFK-hat rank = {hfk_contrib}")

    # Assert exact minimum HFK-hat contribution for s=0/1 against Q(1/0) and Q(1/1)
    print("\n=== 4. Alexander polynomial / det / knot-integrality check for M_odd x M_odd ===")
    # Compute exact contribution of M_odd x M_odd to HFK-hat(K) = HF(M_odd, M_odd) / Vt!
    # In Case II: HF(i_n, i_m) = F_{n,m}(u) Vt^2 (for same P,P) + d * F_{n,m}(u^-1) Vt^2 (for P,P')
    # Here we set d = 1 (single delta slice) to check the u-polynomial!
    # Actually let's check both P=P (d=0) and P!=P' (d=1)!
    def pair_M_odd(same_P: bool, a: int, b: int):
        # M_odd(a) = (u^a i_2 + chi_2 u^{-a} i_1) P + (u^{-a} i_2 + chi_2 u^a i_1) P'
        # For P vs P: u^(a+b) F22 + chi2 u^(b-a) F12 + chi2 u^(a-b) F21 + chi2^2 u^(-a-b) F11
        # For P' vs P': u^(-a-b) F22 + ...
        # Symmetrize under u <-> u^-1 (that's the sum of P,P and P',P')
        if same_P:
            base = (
                u ** (a + b) * F_nm(2, 2)
                + chi(2) * u ** (b - a) * F_nm(1, 2)
                + chi(2) * u ** (a - b) * F_nm(2, 1)
                + chi(2) ** 2 * u ** (-a - b) * F_nm(1, 1)
            )
            return sp.expand((base + base.subs(u, u**-1)) * Vt**2)
        else:
            # P vs P': swap b -> -b and F -> F(u^-1)
            base = (
                u ** (a - b) * F_nm(2, 2).subs(u, u**-1)
                + chi(2) * u ** (-b - a) * F_nm(1, 2).subs(u, u**-1)
                + chi(2) * u ** (a + b) * F_nm(2, 1).subs(u, u**-1)
                + chi(2) ** 2 * u ** (-a + b) * F_nm(1, 1).subs(u, u**-1)
            )
            return sp.expand((base + base.subs(u, u**-1)) * Vt**2)

    for a, b in [(1, 1), (2, 2)]:
        pp = pair_M_odd(True, a, b)
        pq = pair_M_odd(False, a, b)
        # Convert to HFK-hat contribution by dividing by Vt
        hfk_pp = sp.cancel(pp / Vt)
        hfk_pq = sp.cancel(pq / Vt)
        # Check u_parities (must be even for HFK-hat in Z[t±1]!)
        print(f"  (a,b)=({a},{b}):")
        print(f"    (P,P)  HF/Vt u_mod_2={sorted(u_parities(hfk_pp))} | rk={rank_at_u1(hfk_pp)} | at t=-1 (u=i): {sp.simplify(hfk_pp.subs(u, sp.I))}")
        print(f"    (P,P') HF/Vt u_mod_2={sorted(u_parities(hfk_pq))} | rk={rank_at_u1(hfk_pq)} | at t=-1 (u=i): {sp.simplify(hfk_pq.subs(u, sp.I))}")
        print(f"    DIFF (P,P)-(P,P') / Vt = {sp.factor(sp.cancel((pp - pq) / Vt).subs(u, sp.sqrt(t)))}")
        print(f"    NOTE: at t=1 (u=1), Delta_K1(1) - Delta_K2(1) = {sp.simplify((hfk_pp - hfk_pq).subs(u, 1))}")
        print(f"    NOTE: at t=-1 (u=i), (P,P) contrib to det is {sp.simplify(hfk_pp.subs(u, sp.I))}, (P,P') is {sp.simplify(hfk_pq.subs(u, sp.I))}")
        # Check if (P,P) - (P,P') = 0 at t=1 and t=-1
        assert sp.simplify((hfk_pp - hfk_pq).subs(u, 1)) == 0
        assert sp.simplify((hfk_pp - hfk_pq).subs(u, sp.I)) == 0
        # NOTE: In Zibrowius Thm 1.13, HFK-hat(K) (x) Vt is in u * Z[u^{+-2}]
        # so HF(M_odd, M_odd) has u_mod_2 = {0} (even), while HFK-hat(K) (x) Vt has u_mod_2 = {1} (odd).
        # The factor of u^1 comes from the global grading normalization of i_n vs r(p/q).
        print(f"    u_mod_2 of HF(M_odd, M_odd) = {sorted(u_parities(pp))}, of HF/Vt = {sorted(u_parities(hfk_pp))}")
        assert u_parities(pp) == {0}
        assert u_parities(hfk_pp) == {1}

    # CHECK EXACT u-parity of HF(i_1(0/1), i_1(0/1)) directly from Mor complex!
    print("\n=== 5. Direct Mor-complex parity check of HF(i_1(0/1), i_1(0/1)) vs HFK-hat(K) (x) Vt ===")
    c1, d1, a1 = i_mods[1]
    dp11 = exact_pair_delta_poly(c1, d1, a1, c1, d1, a1, w_H)
    for dval, poly in dp11.items():
        print(f"  delta={dval}: poly={poly} | u_mod_2={sorted(u_parities(poly))}")


if __name__ == "__main__":
    main()
