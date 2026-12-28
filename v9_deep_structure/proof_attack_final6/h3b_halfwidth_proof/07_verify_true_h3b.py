"""Comprehensive verification of the TRUE H3b identities:
1. Exact relation hw_r(p/q) == hw(D_{p/q}(u)) (from Sub-1: HF(r(p/q), b_1) = V_t^2 D_{p/q}(u))
2. Local system invariance: HF(r(p/q), r_X(s)) = m * HF(r(p/q), r(s)) for m = 1, 2, 3
   (identity, diagonal, Jordan block, cyclic non-self-inverse, degree-3 irreducible)
3. Exact relation for v_s != v_w:
   u(HF(r(p/q), i_n(s; P) (+) i_n(s; Q))) vs u(HF(r(p/q), r(s))) for n = 1, 2, 3, 4!
4. Exact relation for v_s == v_w:
   hw(HF(r(p/q), i_n(s; P) (+) i_n(s; Q))) == hw_r(p'/q') + 2n for n = 1, 2, 3, 4!
5. Gamma_0(2) invariance: hw(r(p/q), r(s)) == hw_r(p'/q') where g(s) = 1/0 (v_s != v_w).
"""
from __future__ import annotations

import math
import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[3]
AUDIT = ROOT / "v9_deep_structure" / "counterexamples_and_audit"
sys.path.insert(0, str(AUDIT))

from test_general_slopes_and_B import build_in_pq
from test_zibrowius_pairing import build_bn, build_type_d_from_segments
from verify_all_mor import compute_mor_exact_stable
from verify_exact_dichotomy import VW, vec2
from verify_lemma_B_and_det2 import check_curved_undirected
from verify_transverse_det2 import check_r_local_system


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
    """Return g = (a, b, c, d) in Gamma_0(2) (c even, ad-bc=1) mapping (q_s, p_s) -> (0, ±1) = 1/0."""
    ps, qs = s
    assert ps % 2 == 1
    if qs % 2 == 0:
        # s in Orbit V: (q_s, p_s) = (even, odd). Choose g such that a*q_s + b*p_s = 0 -> a = p_s, b = -q_s
        # Need p_s * d + q_s * c = 1 with c even.
        # Since p_s is odd, gcd(p_s, 2*q_s) = 1, solve p_s * d + 2*q_s * k = 1
        d = pow(ps, -1, 2 * abs(qs)) if qs != 0 else 1
        if qs != 0:
            k = (1 - ps * d) // (2 * qs)
            c = 2 * k
        else:
            c = 0
        g = (ps, -qs, c, d)
        assert g[0] * g[3] - g[1] * g[2] == 1 and g[2] % 2 == 0
        assert g[0] * qs + g[1] * ps == 0
        return g
    else:
        # s in Orbit D: apply T = (1, 1, 0, 1) first: (q_s, p_s) -> (q_s + p_s, p_s) in Orbit V
        g1 = gamma02_map_to_10((ps, qs + ps))
        # Compose g1 * T
        a, b, c, d = g1
        g = (a, a + b, c, c + d)
        assert g[0] * g[3] - g[1] * g[2] == 1 and g[2] % 2 == 0
        assert g[0] * qs + g[1] * ps == 0
        return g


def gamma02_map_to_01(s: tuple[int, int]) -> tuple[int, int, int, int]:
    """Return g = (a, b, c, d) in Gamma_0(2) (c even, ad-bc=1) mapping (q_s, p_s) -> (±1, 0) = 0/1."""
    ps, qs = s
    assert ps % 2 == 0 and qs % 2 == 1
    # Need c*q_s + d*p_s = 0 -> c = -p_s (even!), d = q_s.
    # Need a*q_s + b*p_s = 1.
    if ps == 0:
        return (1, 0, 0, 1)
    a = pow(qs, -1, abs(ps))
    b = (1 - a * qs) // ps
    g = (a, b, -ps, qs)
    assert g[0] * g[3] - g[1] * g[2] == 1 and g[2] % 2 == 0
    assert g[2] * qs + g[3] * ps == 0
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
    vw = VW[w_H]

    print("=== TEST 1: hw(D_{p/q}(u)) vs hw_r(p/q) (via HF(r(p/q), b_1) = V_t^2 D_{p/q}(u)) ===")
    b1 = build_bn(1)
    t1_cnt = 0
    for p in range(-9, 10, 2):
        for q in range(0, 10):
            if math.gcd(abs(p), q) != 1:
                continue
            rpq = build_r_pq_safe(p, q)
            ud = exact_u_dict(rpq, b1, w_H, max_len=12)
            hw_b1 = max(ud.keys())
            hw_r = hw_of_r(p, q, w_H)
            assert hw_b1 == hw_r + 2, f"FAIL b1 for {p}/{q}: hw_b1={hw_b1}, hw_r={hw_r}"
            t1_cnt += 1
    print(f"  PASS: {t1_cnt}/{t1_cnt} slopes satisfy hw(HF(r(p/q), b_1)) == hw_r(p/q) + 2, i.e., hw(D_{{p/q}}) == hw_r(p/q)!")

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
                if m == 1:
                    u_x = u_base
                else:
                    # Use check_r_local_system builder
                    rs_x = check_r_local_system_builder(s[0], s[1], X)
                    u_x = exact_u_dict(rpq, rs_x, w_H, max_len=12)
                expected = {a: mult * m for a, mult in u_base.items()}
                assert u_x == expected, f"FAIL X={mname} for pq={pq}, s={s}: {u_x} != {expected}"
                assert max(u_x.keys()) == max(u_base.keys())
                t2_cnt += 1
    print(f"  PASS: {t2_cnt}/{t2_cnt} pairs (m = 1, 2, 3 incl. Jordan & non-split irred) satisfy EXACT equality!")

    print("\n=== TEST 3: Exact Gamma_0(2) law for hw(HF(r(p/q), r(s))) = hw_r(g(p/q)) (v_s != v_w) ===")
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
            assert hw_actual == hw_pred, f"FAIL s={s}, pq={pq}, g={g}, pq'={pq_p}: actual={hw_actual}, pred={hw_pred}"
            t3_cnt += 1
    print(f"  PASS: {t3_cnt}/{t3_cnt} pairs satisfy hw(HF(r(p/q), r(s))) == hw_r(g(p/q))!")

    print("\n=== TEST 4: Exact law for v_s != v_w: HF(r(p/q), i_n(s; P) (+) i_n(s; Q)) ===")
    t4_cnt = 0
    for s in [(1, 0), (1, 1), (1, 2), (-1, 2), (3, 2)]:
        g = gamma02_map_to_10(s)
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
                # Check EXACT relation: uP + uQ == 2*n*(u + u^-1)*u_r ???
                # Test!
                pair = Counter(uP)
                for a, m in uQ.items():
                    pair[a] += m
                pred = Counter()
                for a, m in u_r.items():
                    pred[a + 1] += 2 * n * m
                    pred[a - 1] += 2 * n * m
                assert hw_in == hw_r_pair + 1, f"FAIL hw: s={s}, n={n}, pq={pq}: hw_in={hw_in}, hw_r+1={hw_r_pair+1}"
                assert dict(pair) == dict(pred), (
                    f"NOTE: pair != 2n(u+u^-1)u_r for s={s}, n={n}, pq={pq}: pair={dict(pair)}, pred={dict(pred)}"
                )
                t4_cnt += 1
    print(f"  PASS: {t4_cnt}/{t4_cnt} pairs (n=1,2,3,4) satisfy EXACT POLYNOMIAL IDENTITY:")
    print("    HF(r(p/q), i_n(s; P) (+) i_n(s; Q)) == 2n * (u + u^-1) * HF(r(p/q), r(s))!")

    print("\n=== TEST 5: Exact Gamma_0(2) law for v_s == v_w: hw(HF(r(p/q), i_n(s; P) (+) i_n(s; Q))) == hw_r(g(p/q)) + 2n ===")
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
                assert hw_in == hw_pred, f"FAIL v_s==v_w: s={s}, n={n}, pq={pq}, g={g}, pq'={pq_p}: actual={hw_in}, pred={hw_pred}"
                t5_cnt += 1
    print(f"  PASS: {t5_cnt}/{t5_cnt} pairs (n=1,2,3,4, incl. s=2/3) satisfy EXACT hw == hw_r(g(p/q)) + 2n!")


def check_r_local_system_builder(p: int, q: int, X):
    """Build r_X(p/q) directly from build_r_pq_safe(p, q) by tensoring one arrow with X."""
    idems, arrows = build_r_pq_safe(p, q)
    m = len(X)
    n_gen = len(idems)
    new_idems = []
    for idm in idems:
        new_idems.extend([idm] * m)
    new_arrows = []
    # Put X on the first arrow (idx == 0 -> ...) and I_m on all other arrows
    first = True
    for src, typ, L, dst in arrows:
        if first:
            first = False
            for r in range(m):
                for c in range(m):
                    if X[r][c] % 2 == 1:
                        new_arrows.append((src * m + r, typ, L, dst * m + c))
        else:
            for r in range(m):
                new_arrows.append((src * m + r, typ, L, dst * m + r))
    return new_idems, new_arrows


if __name__ == "__main__":
    main()
