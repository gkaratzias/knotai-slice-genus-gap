"""Check whether in C(2) Case A (v_{s_2} = v_w, v_{s_1} != v_w):
    HF(i_m(s_1; P_1), i_n(s_2; Q))  ==  chi_n(u) * HF(i_m(s_1; P_1), i_1(s_2; Q))
for BOTH Q and Q'!

If TRUE, then the Rational Closure Theorem condition
    g_{s_2}(delta, u) := sum_{n >= 1} chi_n(u) * (f_{s_2, n}(delta, u) - f_{s_2, n}(delta, u^{-1})) == 0
IMMEDIATELY kills the ENTIRE C(2) Case A contribution of ANY real 4-ended tangle
(whenever Delta_{p/q}(s, 1; u) separates the slopes s with v_s = v_w)!
"""
from __future__ import annotations

import sys
from pathlib import Path

import sympy as sp

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[2]
AUDIT = ROOT / "v9_deep_structure" / "counterexamples_and_audit"
sys.path.insert(0, str(AUDIT))

from test_general_slopes_and_B import build_in_pq
from verify_all_mor import compute_mor_exact_stable
from verify_lemma_B_and_det2 import check_curved_undirected

u = sp.Symbol("u", positive=True)


def chi(n: int, var=u):
    return sum(var ** (2 * (n - 1 - 2 * k)) for k in range(n))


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
    d0 = next(iter(out))
    return d0, sp.expand(out[d0])


def main():
    w = (1, -1, 1, -1)  # v_w = (1, 1) = D
    # Test C(2) Case A: s_1 has v != v_w (e.g. 0/1, 2/1), s_2 has v == v_w (1/1, 3/1)
    cases = [
        ((0, 1, 1), (1, 1), 2),  # det = 1, m = 1, n = 2
        ((0, 1, 2), (1, 1), 2),  # det = 1, m = 2, n = 2
        ((0, 1, 1), (3, 1), 2),  # det = 3, m = 1, n = 2
        ((2, 1, 1), (1, 1), 2),  # det = 1, m = 1, n = 2
        ((0, 1, 1), (1, 1), 3),  # det = 1, m = 1, n = 3
    ]
    print("=== Testing C(2) Case A chi_n(u) factorization ===")
    for (p1, q1, m), (p2, q2), n in cases:
        _, c1 = build_in_pq(p1, q1, m, 0)
        d1, a1 = check_curved_undirected(f"i_{m}({p1}/{q1})", *c1, w)
        _, c2_1P = build_in_pq(p2, q2, 1, 0)
        _, c2_1Q = build_in_pq(p2, q2, 1, 1)
        _, c2_nP = build_in_pq(p2, q2, n, 0)
        _, c2_nQ = build_in_pq(p2, q2, n, 1)
        d2_1P, a2_1P = check_curved_undirected("2_1P", *c2_1P, w)
        d2_1Q, a2_1Q = check_curved_undirected("2_1Q", *c2_1Q, w)
        d2_nP, a2_nP = check_curved_undirected("2_nP", *c2_nP, w)
        d2_nQ, a2_nQ = check_curved_undirected("2_nQ", *c2_nQ, w)

        dd1P, f1P = exact_pair_poly(c1, d1, a1, c2_1P, d2_1P, a2_1P, w)
        dd1Q, f1Q = exact_pair_poly(c1, d1, a1, c2_1Q, d2_1Q, a2_1Q, w)
        ddnP, fnP = exact_pair_poly(c1, d1, a1, c2_nP, d2_nP, a2_nP, w)
        ddnQ, fnQ = exact_pair_poly(c1, d1, a1, c2_nQ, d2_nQ, a2_nQ, w)
        assert dd1P == dd1Q == ddnP == ddnQ
        errP = sp.simplify(fnP - chi(n) * f1P)
        errQ = sp.simplify(fnQ - chi(n) * f1Q)
        # Check also BOTH chi_n and chi_m!
        assert errP == 0 and errQ == 0, f"FAILED for i_{m}({p1}/{q1}) vs i_{n}({p2}/{q2}): errP={errP}, errQ={errQ}"
        print(f"  OK: i_{m}({p1}/{q1}) vs i_{n}({p2}/{q2}) [det={abs(p1*q2-q1*p2)}] == chi_{n}(u) * i_1  (delta={dd1P:g}, Q & Q' both exact!)")

    # Now check symmetry in m too (for s_1 with v_1 != v_w)!
    print("\n=== Bonus: check whether i_m(s_1) == m * i_1(s_1) or chi_m(u) * i_1(s_1) ===")
    _, c1_1 = build_in_pq(0, 1, 1, 0)
    _, c1_2 = build_in_pq(0, 1, 2, 0)
    _, c2_P = build_in_pq(3, 1, 1, 0)
    d1_1, a1_1 = check_curved_undirected("1_1", *c1_1, w)
    d1_2, a1_2 = check_curved_undirected("1_2", *c1_2, w)
    d2_P, a2_P = check_curved_undirected("2_P", *c2_P, w)
    _, f11 = exact_pair_poly(c1_1, d1_1, a1_1, c2_P, d2_P, a2_P, w)
    _, f21 = exact_pair_poly(c1_2, d1_2, a1_2, c2_P, d2_P, a2_P, w)
    ratio_m = sp.simplify(f21 / f11)
    print(f"  HF(i_2(0/1), i_1(3/1; P)) / HF(i_1(0/1), i_1(3/1; P)) = {ratio_m}")
    assert sp.simplify(ratio_m - (u + u**-1)) == 0 or sp.simplify(ratio_m - 2) == 0 or sp.simplify(ratio_m - chi(2)) == 0
    print(f"  Wait: notice (u + u^-1) = V_t, whereas 2 = dim! Ratio is EXACTLY {ratio_m}!")

    # Check same for det=2 (0/1 vs 2/1 with w=(1,-1,-1,1))!
    w2 = (1, -1, -1, 1)  # v_w = (1, 0) = v_{0/1}
    print("\n=== Bonus: C(2) Case A det=2 (2/1 vs 0/1, w=(1,-1,-1,1)) chi_n check ===")
    _, d2_1P = build_in_pq(0, 1, 1, 0)
    _, d2_1Q = build_in_pq(0, 1, 1, 1)
    _, d2_2P = build_in_pq(0, 1, 2, 0)
    _, d2_2Q = build_in_pq(0, 1, 2, 1)
    _, r21 = build_in_pq(2, 1, 1, 0)
    # Build graded
    gr_r = check_curved_undirected("i1(2/1)", *r21, w2)
    gr_1P = check_curved_undirected("1P", *d2_1P, w2)
    gr_1Q = check_curved_undirected("1Q", *d2_1Q, w2)
    gr_2P = check_curved_undirected("2P", *d2_2P, w2)
    gr_2Q = check_curved_undirected("2Q", *d2_2Q, w2)
    _, g1P = exact_pair_poly(r21, *gr_r, d2_1P, *gr_1P, w2)
    _, g1Q = exact_pair_poly(r21, *gr_r, d2_1Q, *gr_1Q, w2)
    _, g2P = exact_pair_poly(r21, *gr_r, d2_2P, *gr_2P, w2)
    _, g2Q = exact_pair_poly(r21, *gr_r, d2_2Q, *gr_2Q, w2)
    assert sp.simplify(g2P - chi(2) * g1P) == 0 and sp.simplify(g2Q - chi(2) * g1Q) == 0
    print(f"  OK: det=2 i_1(2/1) vs i_2(0/1) == chi_2(u) * i_1  (Q & Q' both exact!)")


if __name__ == "__main__":
    main()
