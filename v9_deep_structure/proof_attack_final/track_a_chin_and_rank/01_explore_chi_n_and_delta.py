"""Exploratory script for Track A:
1. Check universal chi_n(u) factorization across ALL w-cases (v_s == v_w AND v_s != v_w),
   p/q != s, and edge cases (p/q == s, v_{s1} == v_w, s1 == s2).
2. Map out HF(r(p/q), i_1(0/1; P)) and Delta_{p/q}(0/1, 1; delta, u) for w=(1,-1,-1,1)
   across many rational slopes p/q to discover the EXACT closed-form formula!
"""
from __future__ import annotations

import sys
from pathlib import Path

import sympy as sp

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[3]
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


def exact_pair_dict(c1, d1, a1, c2, d2, a2, w, max_len=10):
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
    return {d: sp.expand(v) for d, v in out.items()}


def section1_chi_n_edge_cases():
    print("=== SECTION 1a: HF(r(p/q), i_n(s; P)) vs chi_n(u) * HF(r(p/q), i_1(s; P)) ===")
    # Test BOTH v_s == v_w AND v_s != v_w!
    cases = [
        # (desc, w, (pr, qr), (ps, qs), n, pair)
        ("v_s == v_w, det=1, n=2", (1, -1, -1, 1), (1, 1), (0, 1), 2, 0),
        ("v_s == v_w, det=1, n=3", (1, -1, -1, 1), (1, 1), (0, 1), 3, 0),
        ("v_s == v_w, det=1, n=2, P'", (1, -1, -1, 1), (1, 1), (0, 1), 2, 1),
        ("v_s == v_w, det=3, n=2", (1, -1, -1, 1), (3, 1), (0, 1), 2, 0),
        ("v_s == v_w, det=2, n=2", (1, -1, -1, 1), (2, 1), (0, 1), 2, 0),
        ("v_s != v_w, det=1, n=2", (1, -1, 1, -1), (1, 0), (0, 1), 2, 0),
        ("v_s != v_w, det=1, n=3", (1, -1, 1, -1), (1, 0), (0, 1), 3, 0),
        ("v_s != v_w, det=2, n=2", (1, -1, 1, -1), (2, 1), (0, 1), 2, 0),
        ("v_s != v_w, det=3, n=2", (1, -1, 1, -1), (3, 1), (0, 1), 2, 0),
        ("v_s != v_w, det=1, p=1/1, n=2", (1, -1, 1, -1), (1, 1), (0, 1), 2, 0),
        ("SAME SLOPE p/q==s, v_s==v_w, n=2", (1, -1, -1, 1), (0, 1), (0, 1), 2, 0),
        ("SAME SLOPE p/q==s, v_s!=v_w, n=2", (1, -1, 1, -1), (0, 1), (0, 1), 2, 0),
    ]
    for desc, w, (pr, qr), (ps, qs), n, pair in cases:
        cR = build_r_pq_fixed(pr, qr)
        try:
            dR, aR = check_curved_undirected("r", *cR, w)
        except AssertionError as e:
            print(f"  {desc:36s}: INADMISSIBLE r({pr}/{qr}) for w={w}")
            continue
        _, c1 = build_in_pq(ps, qs, 1, pair)
        d1, a1 = check_curved_undirected("i1", *c1, w)
        _, cn = build_in_pq(ps, qs, n, pair)
        dn, an = check_curved_undirected("in", *cn, w)
        f1 = exact_pair_dict(cR, dR, aR, c1, d1, a1, w)
        fn = exact_pair_dict(cR, dR, aR, cn, dn, an, w)
        ok_chi = (set(f1.keys()) == set(fn.keys())) and all(
            sp.simplify(fn[d] - chi(n) * f1[d]) == 0 for d in f1
        )
        ok_n = (set(f1.keys()) == set(fn.keys())) and all(
            sp.simplify(fn[d] - n * f1[d]) == 0 for d in f1
        )
        print(f"  {desc:36s}: chi_n={str(ok_chi):5s} | n={str(ok_n):5s} | f1={f1} | fn={fn}")

    print("\n=== SECTION 1b: Edge cases for HF(i_m(s1), i_n(s2)) ===")
    # Check v_{s1} == v_w != v_{s2}, v_{s1} == v_{s2} == v_w, v_{s1} != v_w != v_{s2}, s1 == s2
    cases_b = [
        ("v1!=vw=v2, s1=1/1, s2=0/1, m=2, n=2", (1, -1, -1, 1), (1, 1, 2, 0), (0, 1, 2, 0)),
        ("v1=v2=vw, s1=0/1, s2=2/1, m=1, n=2", (1, -1, -1, 1), (0, 1, 1, 0), (2, 1, 2, 0)),
        ("v1=v2=vw, s1=0/1, s2=2/1, m=2, n=2", (1, -1, -1, 1), (0, 1, 2, 0), (2, 1, 2, 0)),
        ("v1=v2=vw, s1=s2=0/1, P=Q, m=1, n=2", (1, -1, -1, 1), (0, 1, 1, 0), (0, 1, 2, 0)),
        ("v1!=vw, v2!=vw, s1=1/0, s2=1/1, m=1, n=2", (1, -1, -1, 1), (1, 0, 1, 0), (1, 1, 2, 0)),
    ]
    for desc, w, (p1, q1, m, pair1), (p2, q2, n, pair2) in cases_b:
        cR = build_r_pq_fixed(p1, q1)
        try:
            dR, aR = check_curved_undirected("r", *cR, w)
        except AssertionError:
            print(f"  {desc:42s}: INADMISSIBLE r({p1}/{q1}) for w={w}")
            continue
        _, c1 = build_in_pq(p1, q1, m, pair1)
        d1, a1 = check_curved_undirected("i1", *c1, w)
        _, c2_1 = build_in_pq(p2, q2, 1, pair2)
        d2_1, a2_1 = check_curved_undirected("c2_1", *c2_1, w)
        _, c2_n = build_in_pq(p2, q2, n, pair2)
        d2_n, a2_n = check_curved_undirected("c2_n", *c2_n, w)
        f_ref = exact_pair_dict(cR, dR, aR, c2_1, d2_1, a2_1, w)
        f_got = exact_pair_dict(c1, d1, a1, c2_n, d2_n, a2_n, w)
        f_1n = exact_pair_dict(cR, dR, aR, c2_n, d2_n, a2_n, w)
        ok_formula = (set(f_ref.keys()) == set(f_got.keys())) and all(
            sp.simplify(f_got[d] - m * chi(n) * Vt * f_ref[d]) == 0 for d in f_ref
        )
        print(f"  {desc:42s}: m*chi_n*Vt*ref={str(ok_formula):5s}")
        if not ok_formula:
            print(f"    ref={f_ref}")
            print(f"    1,n={f_1n}")
            print(f"    got={f_got}")


def section2_delta_closed_form():
    print("\n=== SECTION 2: HF(r(p/q), i_1(0/1; P)) for w=(1,-1,-1,1) (v_w = H) ===")
    w = (1, -1, -1, 1)  # v_w = H = (1, 0): slope 0/1 has P={2,3} (-,-) and Q={1,4} (+,+)
    _, cP = build_in_pq(0, 1, 1, 0)
    _, cQ = build_in_pq(0, 1, 1, 1)
    dP, aP = check_curved_undirected("P", *cP, w)
    dQ, aQ = check_curved_undirected("Q", *cQ, w)
    # Test wide range of (p, q) with p odd (D-class or V-class: v_{p/q} != H)
    # Note: for s = 0/1, det = |p|!
    slopes = [
        (1, 0), (1, 1), (-1, 1), (1, 2), (-1, 2), (1, 3), (-1, 3),
        (2, 1), (-2, 1), (3, 1), (-3, 1), (3, 2), (-3, 2), (4, 1), (-4, 1),
        (5, 1), (-5, 1),
    ]
    print(f"  {'p/q':>6s} | {'det':>3s} | {'p mod 2':>7s} | {'q mod 2':>7s} | {'fP / Vt':>28s} | {'(fP - fQ) / Vt':>28s}")
    print("-" * 96)
    for p, q in slopes:
        cR = build_r_pq_fixed(p, q)
        try:
            dR, aR = check_curved_undirected(f"r({p}/{q})", *cR, w)
        except AssertionError:
            continue
        fP = exact_pair_dict(cR, dR, aR, cP, dP, aP, w)
        fQ = exact_pair_dict(cR, dR, aR, cQ, dQ, aQ, w)
        assert len(fP) == 1 and set(fP.keys()) == set(fQ.keys())
        d0 = next(iter(fP))
        p_e, q_e = fP[d0], fQ[d0]
        assert sp.simplify(p_e - q_e.subs(u, u**-1)) == 0
        qp = sp.expand(sp.simplify(p_e / Vt))
        qd = sp.expand(sp.simplify((p_e - q_e) / Vt))
        print(f"  {f'{p}/{q}':>6s} | {abs(p):3d} | {p%2:7d} | {q%2:7d} | {str(qp):>28s} | {str(qd):>28s}")


if __name__ == "__main__":
    section1_chi_n_edge_cases()
    section2_delta_closed_form()
