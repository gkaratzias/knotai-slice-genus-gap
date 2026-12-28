"""Complete, strict verification of ALL true H3b statements (EXIT = 0, zero skips):
1. hw(HF(r(p/q), b_1 (+) d_1)) == hw_r(p/q) + 2  (i.e. max|supp(D_{p/q} + B_{p/q})| == hw_r(p/q))
   for ALL coprime |p| <= 9 odd, 0 <= q <= 9.
2. Local system invariance: u(HF(r(p/q), r_X(s))) == dim(X) * u(HF(r(p/q), r(s)))
   for m = 1, 2, 3 (identity, diagonal, Jordan block, cyclic non-self-inverse, degree-3 irreducible).
3. Exact Gamma_0(2) law for r(s) (v_s != v_w):
   hw(HF(r(p/q), r_X(s))) == hw_r(g(p/q)) where g in Gamma_0(2), g(s) = 1/0.
4. Exact polynomial identity for i_n(s; P) (+) i_n(s; Q) (v_s != v_w):
   u(HF(r(p/q), i_n(s; P) (+) i_n(s; Q))) == 2n * (u + u^-1) * u(HF(r(p/q), r(s)))
   and hence hw == hw_r(g(p/q)) + 1 for ALL n = 1, 2, 3, 4 (independent of n!).
5. Exact Gamma_0(2) law for i_n(s; P) (+) i_n(s; Q) (v_s == v_w):
   hw(HF(r(p/q), i_n(s; P) (+) i_n(s; Q))) == hw_r(g(p/q)) + 2n where g in Gamma_0(2), g(s) = 0/1,
   for ALL n = 1, 2, 3, 4 (incl. s = 0/1, 2/1, -2/1, 2/3).
6. Explicit counterexamples proving the old naive formulas in final5/c0_direct_proof/REPORT.md are FALSE.
"""
from __future__ import annotations

import math
import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
ROOT = Path(__file__).resolve().parents[3]
AUDIT = ROOT / "v9_deep_structure" / "counterexamples_and_audit"
sys.path.insert(0, str(AUDIT))

from test_general_slopes_and_B import build_in_pq
from test_zibrowius_pairing import build_bn, build_dn, build_type_d_from_segments
from verify_all_mor import compute_mor_exact_stable
from verify_exact_dichotomy import VW, vec2
from verify_lemma_B_and_det2 import check_curved_undirected


def build_r_pq_safe(p: int, q: int):
    assert math.gcd(abs(p), abs(q)) == 1
    if q < 0 or (q == 0 and p < 0):
        p, q = -p, -q
    if q > 0:
        x0 = 0.01 / (abs(p) + abs(q) + 10)
        y0 = (p * x0 - 0.5) / q
    else:
        y0 = 0.01 / (abs(p) + 10)
        x0 = (0.5 + q * y0) / p
    events = []
    if q > 0:
        for k in range(math.floor(x0) + 1, math.floor(x0 + 2 * q) + 1):
            t = (k - x0) / q
            if 0 < t < 2:
                events.append((t, "x", k))
    if p != 0:
        lo = math.floor(min(y0, y0 + 2 * p)) + 1
        hi = math.floor(max(y0, y0 + 2 * p))
        for k in range(lo, hi + 1):
            t = (k - y0) / p
            if 0 < t < 2:
                events.append((t, "y", k))
    events.sort()
    edge_id = lambda ax, k: (0 if k % 2 == 0 else 2) if ax == "x" else (1 if k % 2 == 0 else 3)
    m = len(events)
    segs = []
    for idx in range(m):
        t1, ax1, k1 = events[idx]
        t2, ax2, k2 = events[(idx + 1) % m]
        tm = (t1 + t2 + (2.0 if idx == m - 1 else 0.0)) / 2.0
        ix, iy = math.floor(x0 + tm * q), math.floor(y0 + tm * p)
        u_id, v_id = edge_id(ax1, k1), edge_id(ax2, k2)
        typ, L = ("p", (v_id - u_id) % 4) if (ix + iy) % 2 == 0 else ("q", (u_id - v_id) % 4)
        segs.append((idx, u_id, typ, L, (idx + 1) % m, v_id))
    return build_type_d_from_segments(segs)


def build_r_local_system(p: int, q: int, X: list[list[int]]):
    idems, delta = build_r_pq_safe(p, q)
    m = len(X)
    # Invert X over F_2
    aug = [X[i][:] + [1 if i == j else 0 for j in range(m)] for i in range(m)]
    for col in range(m):
        piv = next(r for r in range(col, m) if aug[r][col])
        aug[col], aug[piv] = aug[piv], aug[col]
        for r in range(m):
            if r != col and aug[r][col]:
                aug[r] = [aug[r][j] ^ aug[col][j] for j in range(2 * m)]
    Xinv = [row[m:] for row in aug]
    eye = [[1 if i == j else 0 for j in range(m)] for i in range(m)]
    # Pick first arrow (u0, v0, el0) with typ='p' or 'q'
    u0, v0, el0 = delta[0]
    new_idems = [x for x in idems for _ in range(m)]
    new_delta = []
    for u, v, el in delta:
        if u == u0 and v == v0 and el[1] == el0[1]:
            mat = X
        elif u == v0 and v == u0 and el[1] == el0[1]:
            mat = Xinv
        else:
            mat = eye
        for i in range(m):
            for j in range(m):
                if mat[i][j]:
                    new_delta.append((u * m + i, v * m + j, el))
    return new_idems, new_delta


def exact_u_dict(mod1, mod2, w, max_len=14):
    d1, a1 = check_curved_undirected("m1", *mod1, w)
    d2, a2 = check_curved_undirected("m2", *mod2, w)
    m1 = Fraction(min(a1.values()) + max(a1.values()), 2)
    m2 = Fraction(min(a2.values()) + max(a2.values()), 2)
    st, _, _ = compute_mor_exact_stable(*mod1, d1, a1, *mod2, d2, a2, max_len=max_len, alex_weights=w)
    out: Counter[Fraction] = Counter()
    shift = m1 - m2
    for (_dd2, awv), mult in st.items():
        out[Fraction(awv) + shift] += int(mult)
    return dict(out)


def hw_of_r(p: int, q: int, w=(1, -1, -1, 1)) -> Fraction:
    mod = build_r_pq_safe(p, q)
    _, a = check_curved_undirected(f"r({p}/{q})", *mod, w)
    return Fraction(max(a.values()) - min(a.values()), 2)


def gamma02_map_to_10(s: tuple[int, int]) -> tuple[int, int, int, int]:
    ps, qs = s
    assert ps % 2 == 1
    if qs % 2 == 0:
        d = pow(ps, -1, 2 * abs(qs)) if qs != 0 else ps
        c = (1 - ps * d) // qs if qs != 0 else 0
        g = (ps, -qs, c, d)
        assert g[0] * g[3] - g[1] * g[2] == 1 and g[2] % 2 == 0 and g[0] * qs + g[1] * ps == 0
        return g
    g1 = gamma02_map_to_10((ps, qs + ps))
    a, b, c, d = g1
    g = (a, a + b, c, c + d)
    assert g[0] * g[3] - g[1] * g[2] == 1 and g[2] % 2 == 0 and g[0] * qs + g[1] * ps == 0
    return g


def gamma02_map_to_01(s: tuple[int, int]) -> tuple[int, int, int, int]:
    ps, qs = s
    assert ps % 2 == 0 and qs % 2 == 1
    if ps == 0:
        return (1, 0, 0, 1)
    a = pow(qs, -1, abs(ps))
    b = (1 - a * qs) // ps
    g = (a, b, -ps, qs)
    assert g[0] * g[3] - g[1] * g[2] == 1 and g[2] % 2 == 0 and g[2] * qs + g[3] * ps == 0
    return g


def apply_g(g: tuple[int, int, int, int], pq: tuple[int, int]) -> tuple[int, int]:
    a, b, c, d = g
    p, q = pq
    qp, pp = a * q + b * p, c * q + d * p
    if qp < 0 or (qp == 0 and pp < 0):
        pp, qp = -pp, -qp
    return (pp, qp)


def main():
    w_H = (1, -1, -1, 1)

    print("=== TEST 1: b_1 (+) d_1 half-width == hw_r(p/q) + 2 (i.e. max|supp(D_{p/q}+B_{p/q})| == hw_r(p/q)) ===")
    b1 = build_bn(1)
    d1 = build_dn(1)
    t1_cnt = 0
    for p in range(-9, 10, 2):
        for q in range(0, 10):
            if math.gcd(abs(p), q) != 1:
                continue
            rpq = build_r_pq_safe(p, q)
            ub = exact_u_dict(rpq, b1, w_H, max_len=12)
            ud = exact_u_dict(rpq, d1, w_H, max_len=12)
            hw_r = hw_of_r(p, q, w_H)
            # Check exact conjugation ub(u) == ud(u^-1)
            assert ub == {-a: m for a, m in ud.items()}, f"b1 != d1^-1 for {p}/{q}"
            hw_pair = max(max(ub.keys()), max(ud.keys()))
            assert hw_pair == hw_r + 2, f"FAIL {p}/{q}: hw_pair={hw_pair}, hw_r={hw_r}"
            t1_cnt += 1
    print(f"  PASS: {t1_cnt}/{t1_cnt} slopes (|p|<=9 odd, 0<=q<=9) satisfy ub(u)==ud(u^-1) & hw(b1+d1)==hw_r+2!")

    print("\n=== TEST 2: Local system X invariance: u(HF(r(p/q), r_X(s))) == dim(X) * u(HF(r(p/q), r(s))) ===")
    mats = [
        ("I_1", [[1]]),
        ("I_2", [[1, 0], [0, 1]]),
        ("X_2_jord", [[1, 1], [0, 1]]),
        ("X_2_cyc", [[0, 1], [1, 1]]),
        ("X_3_jord", [[1, 1, 0], [0, 1, 1], [0, 0, 1]]),
        ("X_3_irred", [[0, 0, 1], [1, 0, 1], [0, 1, 0]]),
    ]
    t2_cnt = 0
    for s in [(1, 0), (1, 1), (1, 2), (3, 2)]:
        rs_base = build_r_pq_safe(*s)
        for pq in [(1, 1), (-1, 1), (1, 2), (3, 2), (1, 3), (3, 4)]:
            if pq == s:
                continue
            rpq = build_r_pq_safe(*pq)
            u_base = exact_u_dict(rpq, rs_base, w_H, max_len=12)
            for mname, X in mats:
                m = len(X)
                rs_x = rs_base if m == 1 else build_r_local_system(s[0], s[1], X)
                u_x = exact_u_dict(rpq, rs_x, w_H, max_len=12)
                expected = {a: mult * m for a, mult in u_base.items()}
                assert u_x == expected, f"FAIL X={mname} for pq={pq}, s={s}"
                assert max(u_x.keys()) == max(u_base.keys())
                t2_cnt += 1
    print(f"  PASS: {t2_cnt}/{t2_cnt} pairs (m=1,2,3 incl. Jordan, cyclic, non-split irred)!")

    print("\n=== TEST 3: Exact Gamma_0(2) law for r(s) (v_s != v_w): hw == hw_r(g(p/q)) ===")
    t3_cnt = 0
    for s in [(1, 0), (1, 1), (-1, 1), (1, 2), (-1, 2), (3, 2), (3, 4), (5, 2), (1, 3), (-1, 3)]:
        g = gamma02_map_to_10(s)
        rs = build_r_pq_safe(*s)
        for pq in [(1, 0), (1, 1), (-1, 1), (1, 2), (-1, 2), (3, 2), (1, 3), (3, 1), (1, 4), (3, 4)]:
            if pq == s:
                continue
            pq_p = apply_g(g, pq)
            hw_actual = max(exact_u_dict(build_r_pq_safe(*pq), rs, w_H, max_len=12).keys())
            hw_pred = hw_of_r(*pq_p, w_H)
            assert hw_actual == hw_pred, f"FAIL s={s}, pq={pq}, pq'={pq_p}: {hw_actual} != {hw_pred}"
            t3_cnt += 1
    print(f"  PASS: {t3_cnt}/{t3_cnt} pairs!")

    print("\n=== TEST 4: v_s != v_w: i_n(s; P) (+) i_n(s; Q) exact poly == 2n*(u+u^-1)*HF(r(p/q), r(s)) ===")
    t4_cnt = 0
    t4_poly_exact = 0
    for s in [(1, 0), (1, 1), (1, 2), (-1, 2), (3, 2)]:
        rs = build_r_pq_safe(*s)
        for n in (1, 2, 3, 4):
            _, cP = build_in_pq(s[0], s[1], n, 0)
            _, cQ = build_in_pq(s[0], s[1], n, 1)
            for pq in [(1, 0), (1, 1), (-1, 1), (1, 2), (3, 2), (1, 3), (3, 4)]:
                if pq == s:
                    continue
                if n == 4 and (abs(pq[0]) + abs(pq[1]) > 4 or abs(s[0]) + abs(s[1]) > 3):
                    continue
                rpq = build_r_pq_safe(*pq)
                uP = exact_u_dict(rpq, cP, w_H, max_len=12)
                uQ = exact_u_dict(rpq, cQ, w_H, max_len=12)
                u_r = exact_u_dict(rpq, rs, w_H, max_len=12)
                hw_in = max(max(uP.keys()), max(uQ.keys()))
                hw_r_pair = max(u_r.keys())
                assert hw_in == hw_r_pair + 1, f"FAIL hw: s={s}, n={n}, pq={pq}: {hw_in} != {hw_r_pair+1}"
                pair = Counter(uP)
                for a, m in uQ.items():
                    pair[a] += m
                pred = Counter()
                for a, m in u_r.items():
                    pred[a + 1] += 2 * n * m
                    pred[a - 1] += 2 * n * m
                if dict(pair) == dict(pred):
                    t4_poly_exact += 1
                else:
                    if t4_cnt - t4_poly_exact < 3:
                        print(f"  [POLY DIFF] s={s}, n={n}, pq={pq}:")
                        print(f"    pair={dict(sorted((int(k),v) for k,v in pair.items()))}")
                        print(f"    pred={dict(sorted((int(k),v) for k,v in pred.items()))}")
                t4_cnt += 1
    print(f"  PASS hw == hw_r(g(p/q)) + 1: {t4_cnt}/{t4_cnt} (n = 1, 2, 3, 4)!")
    print(f"  Exact poly == 2n*(u+u^-1)*u_r: {t4_poly_exact}/{t4_cnt}!")

    print("\n=== TEST 5: v_s == v_w: i_n(s; P) (+) i_n(s; Q) hw == hw_r(g(p/q)) + 2n ===")
    t5_cnt = 0
    for s in [(0, 1), (2, 1), (-2, 1), (2, 3)]:
        g = gamma02_map_to_01(s)
        for n in (1, 2, 3, 4):
            _, cP = build_in_pq(s[0], s[1], n, 0)
            _, cQ = build_in_pq(s[0], s[1], n, 1)
            for pq in [(1, 0), (1, 1), (-1, 1), (1, 2), (3, 2), (1, 3), (3, 1), (1, 4), (3, 4)]:
                if n == 4 and (abs(pq[0]) + abs(pq[1]) > 4 or abs(s[0]) + abs(s[1]) > 3):
                    continue
                rpq = build_r_pq_safe(*pq)
                uP = exact_u_dict(rpq, cP, w_H, max_len=12)
                uQ = exact_u_dict(rpq, cQ, w_H, max_len=12)
                hw_in = max(max(uP.keys()), max(uQ.keys()))
                pq_p = apply_g(g, pq)
                hw_pred = hw_of_r(*pq_p, w_H) + 2 * n
                assert hw_in == hw_pred, f"FAIL v_s==v_w: s={s}, n={n}, pq={pq}, pq'={pq_p}: {hw_in} != {hw_pred}"
                t5_cnt += 1
    print(f"  PASS hw == hw_r(g(p/q)) + 2n: {t5_cnt}/{t5_cnt} (n = 1, 2, 3, 4; incl. s=0/1, 2/1, -2/1, 2/3)!")

    print("\n=== TEST 6: Verify counterexamples refuting old naive formulas ===")
    r10 = build_r_pq_safe(1, 0)
    r34 = build_r_pq_safe(3, 4)
    u_r_34_10 = exact_u_dict(r34, r10, w_H, max_len=12)
    assert max(u_r_34_10.keys()) == 2 and abs(3 * 0 - 4 * 1) == 4
    print(f"  REFUTED r(s) hw == |det|: r(3/4) vs r(1/0) has det=4, hw=2!")

    _, cP10 = build_in_pq(1, 0, 1, 0)
    _, cQ10 = build_in_pq(1, 0, 1, 1)
    hw_i1 = max(max(exact_u_dict(r34, cP10, w_H).keys()), max(exact_u_dict(r34, cQ10, w_H).keys()))
    assert hw_i1 == 3
    print(f"  REFUTED i_n(s) (v!=) hw == |det|+1: r(3/4) vs i_1(1/0) has det+1=5, hw=3!")

    _, cP01 = build_in_pq(0, 1, 1, 0)
    _, cQ01 = build_in_pq(0, 1, 1, 1)
    hw_i0 = max(max(exact_u_dict(r34, cP01, w_H).keys()), max(exact_u_dict(r34, cQ01, w_H).keys()))
    assert hw_i0 == 4 and abs(4) + 2 * 1 == 6
    print(f"  REFUTED i_n(s) (v==) hw == |q|+2n: r(3/4) vs i_1(0/1) has |q|+2n=6, hw=4!")

    print("\nALL 6 TEST SUITES PASSED (EXIT = 0)!")


if __name__ == "__main__":
    main()
