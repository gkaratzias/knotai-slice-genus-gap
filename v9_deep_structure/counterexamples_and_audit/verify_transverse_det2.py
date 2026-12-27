"""Deep check of:
1. Transverse pairs i_n(p1/q1; P) vs i_m(p2/q2; Q) and Q' — properly SYMMETRICALLY CENTERED!
   Specifically: center every curve C so that min(aw(C)) + max(aw(C)) == 0 (the unique
   conjugation-symmetric centering for single curves)!
   Check ALL slopes: (0/1, 1/0), (0/1, 1/1), (0/1, 1/2), (1/1, -1/1), (0/1, 2/1), (1/2, -1/2)
   and n, m in {1, 2}!
2. r_X(p1/q1) vs i_m(p2/q2; Q) and Q' (properly centered!).
3. Missing Lemma B: r_X(0/1) vs r_{X^{-1}}(0/1) for non-self-inverse X in GL(3, F_2)!
"""
from __future__ import annotations

from collections import Counter
import math
from test_zibrowius_pairing import (
    build_type_d_from_segments, check_curved_type_d,
)
from test_general_slopes_and_B import build_in_pq
from verify_all_mor import compute_mor_exact_stable, fmt


def build_r_pq_fixed(p: int, q: int):
    assert math.gcd(abs(p), abs(q)) == 1
    if q < 0 or (q == 0 and p < 0):
        p, q = -p, -q
    # Irrational-like offset missing ALL integer lines and avoiding endpoints t=0
    x0, y0 = 0.13, 0.37
    # Ensure line (x0, y0) + t*(q, p) misses Z^2: check p*x0 - q*y0 not in Z
    assert abs((p * x0 - q * y0) - round(p * x0 - q * y0)) > 1e-3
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
    assert len(events) == 2 * (abs(p) + abs(q)), f"got {len(events)} for {p}/{q}"

    def edge_id(axis, k):
        return (0 if k % 2 == 0 else 2) if axis == "x" else (1 if k % 2 == 0 else 3)

    m = len(events)
    segs = []
    for idx in range(m):
        t1, ax1, k1 = events[idx]
        t2, ax2, k2 = events[(idx + 1) % m]
        tm = (t1 + t2 + (2.0 if idx == m - 1 else 0.0)) / 2.0
        ix, iy = math.floor(x0 + tm * q), math.floor(y0 + tm * p)
        u_id, v_id = edge_id(ax1, k1), edge_id(ax2, k2)
        if (ix + iy) % 2 == 0:
            typ, L = "p", (v_id - u_id) % 4
        else:
            typ, L = "q", (u_id - v_id) % 4
        assert L in (1, 2, 3)
        segs.append((idx, u_id, typ, L, (idx + 1) % m, v_id))
    return build_type_d_from_segments(segs)


def center_gradings(d2, aw):
    # Return shifted d2, aw (using twice the value? Let's keep integer by multiplying aw by 2 if odd midpoint!)
    lo_a, hi_a = min(aw.values()), max(aw.values())
    mid2 = lo_a + hi_a  # 2 * midpoint
    return d2, {k: 2 * v - mid2 for k, v in aw.items()}  # store 2*aw!


def center_d2(d2):
    lo, hi = min(d2.values()), max(d2.values())
    return {k: 2 * v - (lo + hi) for k, v in d2.items()}


def mor_centered(c1, d1, a1, c2, d2, a2, w, max_len=8):
    # Use raw integer gradings, then subtract midpoint shift from output keys!
    st, _, _ = compute_mor_exact_stable(*c1, d1, a1, *c2, d2, a2, max_len=max_len, alex_weights=w)
    mid_a1 = (min(a1.values()) + max(a1.values())) / 2.0
    mid_a2 = (min(a2.values()) + max(a2.values())) / 2.0
    mid_d1 = (min(d1.values()) + max(d1.values())) / 2.0
    mid_d2 = (min(d2.values()) + max(d2.values())) / 2.0
    out = Counter()
    for (dd2, aw), cnt in st.items():
        # A(f) = A2 - A1 + ...; shifting A_i -> A_i - mid_i shifts A(f) by -(mid_a2 - mid_a1)
        out[(dd2 / 2.0 - (mid_d2 - mid_d1) / 2.0, aw - (mid_a2 - mid_a1))] += cnt
    return out


def fmt_c(hom: Counter) -> str:
    if not hom:
        return "0"
    return " + ".join(f"{cnt}*d^{d:g}*u^{a:g}" for (d, a), cnt in sorted(hom.items()))


def check_r_local_system(p, q, X_rows):
    idems, arrows = build_r_pq_fixed(p, q)
    k = len(X_rows)
    aug = [X_rows[i][:] + [1 if i == j else 0 for j in range(k)] for i in range(k)]
    for col in range(k):
        piv = next(r for r in range(col, k) if aug[r][col])
        aug[col], aug[piv] = aug[piv], aug[col]
        for r in range(k):
            if r != col and aug[r][col]:
                aug[r] = [aug[r][j] ^ aug[col][j] for j in range(2 * k)]
    Xinv = [row[k:] for row in aug]
    new_idems = [x for x in idems for _ in range(k)]
    new_arrows = []
    for u, v, el in arrows:
        if u == 0 and v == 1 and el[1] == "p":
            mat = X_rows
        elif u == 1 and v == 0 and el[1] == "p":
            mat = Xinv
        else:
            mat = [[1 if i == j else 0 for j in range(k)] for i in range(k)]
        for i in range(k):
            for j in range(k):
                if mat[i][j]:
                    new_arrows.append((u * k + i, v * k + j, el))
    return new_idems, new_arrows


def main():
    print("=== 1. CENTERED Transverse Pairs: i_n(p1/q1; P) vs i_m(p2/q2; Q vs Q') ===")
    cases = [
        ((0, 1), 1, (1, 0), 1),
        ((0, 1), 1, (1, 1), 1),
        ((0, 1), 1, (1, 2), 1),
        ((0, 1), 2, (1, 1), 1),
        ((0, 1), 2, (1, 0), 2),
        ((1, 1), 1, (-1, 1), 1),   # det = 2!
        ((1, 1), 2, (-1, 1), 1),   # det = 2!
        ((1, 1), 2, (-1, 1), 2),   # det = 2!
        ((0, 1), 1, (2, 1), 1),    # det = 2!
        ((1, 2), 1, (-1, 2), 1),   # det = 4!
    ]
    for (p1, q1), n, (p2, q2), m in cases:
        pp1, c1 = build_in_pq(p1, q1, n, 0)
        qpa, c2a = build_in_pq(p2, q2, m, 0)
        qpb, c2b = build_in_pq(p2, q2, m, 1)
        det = abs(p1 * q2 - p2 * q1)
        print(f"\n  i_{n}({p1}/{q1};{pp1}) vs i_{m}({p2}/{q2};{qpa} vs {qpb}) [det={det}]:")
        for w in [(1, -1, 1, -1), (1, 1, -1, -1), (1, -1, -1, 1)]:
            d1, a1 = check_curved_type_d("c1", *c1, alex_weights=w)
            d2a, a2a = check_curved_type_d("c2a", *c2a, alex_weights=w)
            d2b, a2b = check_curved_type_d("c2b", *c2b, alex_weights=w)
            sa = mor_centered(c1, d1, a1, c2a, d2a, a2a, w, max_len=8)
            sb = mor_centered(c1, d1, a1, c2b, d2b, a2b, w, max_len=8)
            # Collapse to u-only and d-only to see shape clearly!
            eq = (sa == sb)
            ua = Counter({a: sum(v for (d, aa), v in sa.items() if aa == a) for (_, a) in sa})
            ub = Counter({a: sum(v for (d, aa), v in sb.items() if aa == a) for (_, a) in sb})
            da = Counter({d: sum(v for (dd, a), v in sa.items() if dd == d) for (d, _) in sa})
            db = Counter({d: sum(v for (dd, a), v in sb.items() if dd == d) for (d, _) in sb})
            print(f"    w={w}: eq={eq} | rk={sum(sa.values())}/{sum(sb.values())} | d_eq={da==db} | u_eq={ua==ub}")
            if not eq:
                print(f"      Q ={qpa}: {fmt_c(sa)}")
                print(f"      Q'={qpb}: {fmt_c(sb)}")

    print("\n=== 2. CENTERED Rational vs Irrational: r(p1/q1) vs i_m(p2/q2; Q vs Q') ===")
    for (p1, q1), (p2, q2), m in [((0, 1), (1, 0), 1), ((0, 1), (1, 1), 1), ((0, 1), (2, 1), 1), ((1, 1), (-1, 1), 1), ((1, 1), (-1, 1), 2)]:
        r1 = build_r_pq_fixed(p1, q1)
        qpa, c2a = build_in_pq(p2, q2, m, 0)
        qpb, c2b = build_in_pq(p2, q2, m, 1)
        det = abs(p1 * q2 - p2 * q1)
        print(f"\n  r({p1}/{q1}) vs i_{m}({p2}/{q2};{qpa} vs {qpb}) [det={det}]:")
        for w in [(1, -1, 1, -1), (1, 1, -1, -1), (1, -1, -1, 1)]:
            try:
                dr, ar = check_curved_type_d("r", *r1, alex_weights=w)
            except AssertionError:
                continue
            d2a, a2a = check_curved_type_d("c2a", *c2a, alex_weights=w)
            d2b, a2b = check_curved_type_d("c2b", *c2b, alex_weights=w)
            sa = mor_centered(r1, dr, ar, c2a, d2a, a2a, w, max_len=8)
            sb = mor_centered(r1, dr, ar, c2b, d2b, a2b, w, max_len=8)
            print(f"    w={w}: eq={sa==sb} | rk={sum(sa.values())}/{sum(sb.values())}")
            if sa != sb:
                print(f"      Q ={qpa}: {fmt_c(sa)}")
                print(f"      Q'={qpb}: {fmt_c(sb)}")

    print("\n=== 3. Missing Lemma B: r_X(0/1) vs r_Y(0/1) for non-self-inverse X in GL(3, F_2) ===")
    X3 = [[0, 0, 1], [1, 0, 1], [0, 1, 0]]     # char poly x^3 + x + 1
    X3_inv = [[1, 1, 0], [0, 0, 1], [1, 0, 0]] # char poly x^3 + x^2 + 1
    rX = check_r_local_system(0, 1, X3)
    rXinv = check_r_local_system(0, 1, X3_inv)
    w = (1, -1, 1, -1)
    dX, aX = check_curved_type_d("rX", *rX, alex_weights=w)
    dXi, aXi = check_curved_type_d("rXinv", *rXinv, alex_weights=w)
    h_same = mor_centered(rX, dX, aX, rX, dX, aX, w, max_len=8)
    h_opp = mor_centered(rX, dX, aX, rXinv, dXi, aXi, w, max_len=8)
    print(f"  X = companion(x^3+x+1), X^-1 = companion(x^3+x^2+1):")
    print(f"  HF(r_X, r_X)    = {fmt_c(h_same)}  (expected 3*(1+d) = dim ker(X^-1 otimes X^t - I) = 3)")
    print(f"  HF(r_X, r_X^-1) = {fmt_c(h_opp)}  (expected 1*(1+d) = dim ker(X^-1 otimes (X^-1)^t - I) = 1)")
    # Also check: X_7 = companion of x^3 + x + 1 paired with Y = companion of x^3 + x^2 + 1 (i.e. X^-1)!
    # Check eigenvalues over F_8: {a, a^2, a^4} vs {a^-1, a^-2, a^-4} = {a^6, a^5, a^3} -> DISJOINT!
    # So dim ker((X^-1)^t otimes X^-1 - I) = 0!!
    # Wait: compute dim ker((X^-1)^t otimes X^-1 - I) directly!
    # Eigenvalues of X^-1 are a^6, a^5, a^3; products of pairs are a^{12}=a^5, a^{11}=a^4, a^{10}=a^3, a^9=a^2, a^8=a, a^6 -> NONE IS 1!!
    # So EXPECTED is 0 (zero)!! Let's see!


if __name__ == "__main__":
    main()
