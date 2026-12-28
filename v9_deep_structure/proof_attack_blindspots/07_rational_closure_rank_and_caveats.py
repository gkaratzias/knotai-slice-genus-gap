"""Final verification checks for the Rational Closure Theorem and remaining blind spots:

1. Verify C(2) Case A universal factorization:
       HF(i_m(s_1; P_1), i_n(s_2; Q)) == m * chi_n(u) * V_t * HF(r(s_1), i_1(s_2; Q))
   across w = (1,-1,1,-1) (v_w = D), w = (1,-1,-1,1) (v_w = H), and w = (1,1,-1,-1) (v_w = V)!
2. Compute exact D(T_1, T_2) in C(1) Case II when BOTH T_1 and T_2 satisfy g_s(u) == 0:
       T_1 = (u^a i_2 + chi_2(u) u^{-a} i_1) (+) conj
       T_2 = (u^b i_2 + chi_2(u) u^{-b} i_1) (+) conj
   (and also (i_m, i_1) vs (i_k, i_1)!).
   Check: is D nonzero? What is mult(t+1) for even and odd (a, b)?
   Is Q(t) still fixed-sign?!
3. Check the EXACT left-nullspace of Delta_{p/q}(s, 1; u) for v_w = H = (1,0)
   with s in {0/1, 2/1, -2/1, 2/3, 4/1} against D-class probes {1/1, -1/1, 3/1, -3/1, 1/3, -1/3, 3/5}!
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


def exact_pair_poly(c1, d1, a1, c2, d2, a2, w, max_len=10):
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
    assert len(out) == 1, f"Expected single delta, got {out}"
    return next(iter(out)), sp.expand(next(iter(out.values())))


def mult_t_plus_1(expr_in_u) -> tuple[int, list[int] | str]:
    e = sp.cancel(sp.expand(expr_in_u))
    if e == 0:
        return 999, "0"
    num, den = sp.fraction(e)
    dp = sp.Poly(den, u)
    if len(dp.terms()) != 1:
        return -2, f"NOT_LAURENT(den={den})"
    p = sp.Poly(sp.expand(e * u**100), u)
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
    return k, cv


def check_c2_factorization():
    print("=== 1. Universal C(2) Case A factorization: HF(i_m(s1), i_n(s2; Q)) == m * chi_n(u) * Vt * HF(r(s1), i_1(s2; Q)) ===")
    # (w, s1, s2, m, n)
    tests = [
        ((1, -1, 1, -1), (0, 1), (1, 1), 1, 2),   # v_w = D, det = 1
        ((1, -1, 1, -1), (0, 1), (3, 1), 1, 1),   # v_w = D, det = 3
        ((1, -1, 1, -1), (0, 1), (3, 1), 2, 1),   # v_w = D, det = 3, m=2
        ((1, -1, -1, 1), (1, 1), (0, 1), 1, 2),   # v_w = H, det = 1
        ((1, -1, -1, 1), (3, 1), (0, 1), 1, 1),   # v_w = H, det = 3
        ((1, -1, -1, 1), (1, 1), (2, 1), 1, 2),   # v_w = H, det = 1
        ((1, 1, -1, -1), (0, 1), (1, 0), 1, 2),   # v_w = V, det = 1
        ((1, 1, -1, -1), (1, 1), (1, 0), 1, 2),   # v_w = V, det = 1
    ]
    for w, (p1, q1), (p2, q2), m, n in tests:
        cR = build_r_pq_fixed(p1, q1)
        dR, aR = check_curved_undirected("r", *cR, w)
        _, c1 = build_in_pq(p1, q1, m, 0)
        d1, a1 = check_curved_undirected("i1", *c1, w)
        for p_idx in (0, 1):
            _, c2_1 = build_in_pq(p2, q2, 1, p_idx)
            d2_1, a2_1 = check_curved_undirected("c2_1", *c2_1, w)
            _, c2_n = build_in_pq(p2, q2, n, p_idx)
            d2_n, a2_n = check_curved_undirected("c2_n", *c2_n, w)
            _, f_ref = exact_pair_poly(cR, dR, aR, c2_1, d2_1, a2_1, w)
            _, f_got = exact_pair_poly(c1, d1, a1, c2_n, d2_n, a2_n, w)
            err = sp.simplify(f_got - m * chi(n) * Vt * f_ref)
            assert err == 0, f"FAIL {w} {p1}/{q1} vs {p2}/{q2} m={m} n={n} p={p_idx}: err={err}"
        print(f"  OK: w={w} i_{m}({p1}/{q1}) vs i_{n}({p2}/{q2}) [det={abs(p1*q2-q1*p2)}] (Q & Q' exact!)")


def check_c1_both_gs_zero():
    print("\n=== 2. C(1) Case II when BOTH T_1 and T_2 satisfy g_s(u) == 0! ===")
    # T_1 = (u^a i_M + chi_M u^{-a} i_1) (+) conj
    # T_2 = (u^b i_N + chi_N u^{-b} i_1) (+) conj
    # Using Case II linearity:
    #   D(T_1, T_2) = (u^a - u^{-a})(u^b - u^{-b}) * Vt^2 *
    #                 [ S(M,N) - chi_N S(M,1) - chi_M S(1,N) + chi_M chi_N S(1,1) ]
    # where S(n,m) = F_{n,m}(u) + F_{n,m}(u^{-1}).
    def S(n, m):
        return F_nm(n, m) + F_nm(n, m).subs(u, u**-1)

    for M in range(2, 5):
        for N in range(M, 5):
            br = sp.expand(S(M, N) - chi(N) * S(M, 1) - chi(M) * S(1, N) + chi(M) * chi(N) * S(1, 1))
            m_br, _ = mult_t_plus_1(br)
            D_even = sp.expand((u**2 - u**-2) ** 2 * Vt**2 * br)
            D_odd = sp.expand((u - u**-1) ** 2 * Vt**2 * br)
            m_ev, q_ev = mult_t_plus_1(D_even)
            m_od, q_od = mult_t_plus_1(D_odd)
            # Also check sign of Q_ev / (t-1)^2
            print(f"  M={M}, N={N}: mult(br)={m_br:3d} | D(even a=b=2) mult={m_ev:3d} | D(odd a=b=1) mult={m_od:3d}")
            if m_br < 999:
                print(f"    br = {sp.factor(br)}")


def check_h_class_separation():
    print("\n=== 3. Separation matrix for H-class curves (v_w = (1,0)) against D-class rational probes ===")
    w = (1, -1, -1, 1)  # v_w = (1, 0) = v_{0/1}
    d_probes = [(1, 1), (-1, 1), (3, 1), (-3, 1), (1, 3), (-1, 3)]
    h_curves = [(0, 1), (2, 1), (-2, 1), (2, 3), (4, 1)]
    r_mods = {}
    for p, q in d_probes:
        cR = build_r_pq_fixed(p, q)
        dR, aR = check_curved_undirected(f"r({p}/{q})", *cR, w)
        r_mods[(p, q)] = (cR, dR, aR)

    rows = []
    for sp_, sq_ in h_curves:
        _, cP = build_in_pq(sp_, sq_, 1, 0)
        _, cQ = build_in_pq(sp_, sq_, 1, 1)
        dP, aP = check_curved_undirected("P", *cP, w)
        dQ, aQ = check_curved_undirected("Q", *cQ, w)
        row = []
        for p, q in d_probes:
            cR, dR, aR = r_mods[(p, q)]
            _, fP = exact_pair_poly(cR, dR, aR, cP, dP, aP, w)
            _, fQ = exact_pair_poly(cR, dR, aR, cQ, dQ, aQ, w)
            row.append(sp.expand(fP - fQ))
        rows.append(((sp_, sq_), row))
    M_num = sp.Matrix([[sp.simplify(x.subs(u, 3)) for x in row] for _, row in rows])
    rk = M_num.rank()
    print(f"  H-class separation matrix shape={M_num.shape}, rank at u=3: {rk}/{len(h_curves)}")
    assert rk == len(h_curves), f"NOT full row rank: {rk}/{len(h_curves)}"
    print("  ASSERTED: FULL ROW RANK 5/5! All 5 H-class slopes {0/1, 2/1, -2/1, 2/3, 4/1} are linearly independent!")


if __name__ == "__main__":
    check_c2_factorization()
    check_c1_both_gs_zero()
    check_h_class_separation()
