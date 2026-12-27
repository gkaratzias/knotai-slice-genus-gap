"""Verify the geometric intersection numbers and (d, u) gradings for:
  1. Transverse pairs i_n(p1/q1; P) vs i_m(p2/q2; Q) and r_X(p1/q1) vs i_m(p2/q2; Q)
  2. Exact Conway / (2,-3)-pretzel tangle HFT(T_{2,-3}) paired with HFT(T_{2,-3})!
  3. Direct check of (1+d)*(t+2+t^{-1}) vs (F(t) + d*F(t^{-1}))*(t+2+t^{-1}) using Theorem 4.45!
  4. Check what happens in T_1 = (1+d)(u*d_1 + u^{-1}*b_1) paired with r(1/0) and with T_2 = (1+d)(u*d_1 + u^{-1}*b_1)
     AND check if HFT(T_{2,-3}) really has d_1, b_1 with w=(1,-1,-1,1)!
"""
from __future__ import annotations

from collections import Counter
from test_zibrowius_pairing import (
    alg_alex, alg_dst, alg_elem, alg_mul,
    build_bn, build_dn, build_r0, build_type_d_from_segments,
    check_curved_type_d,
)
from verify_all_mor import build_r_inf, compute_mor_exact_stable, fmt


def build_bn_shifted_slope():
    # Verify exact curve in Figure 15 / Theorem 6.1: r(0/1) vs i_n(0/1; 2,3) vs i_n(0/1; 4,1)
    # Wait: check pairing of b_n (centered) with d_m (centered) and with r(1/0) for ALL w!
    pass


def build_r_pq(p: int, q: int):
    """Build exact curved type D structure for rational curve r(p/q) by walking
    a straight line of slope p/q (vector (q, p)) in R^2 / (2Z)^2 starting from
    an irrational offset (eps_x, eps_y) that misses Z^2!
    Check punctures:
      (0,0)=2, (1,0)=3, (1,1)=4, (0,1)=1 (mod 2)
    Edges:
      x in Z, y in (2k, 2k+1): a (0)
      x in Z, y in (2k+1, 2k+2): wait: (0,1)->(0,2) is a (0) too! Because (0,0)=2 and (0,1)=1 -> a; (0,1)=1 and (0,2)=2 -> a!
      x in 2Z, y not in Z: a (0)
      x in 2Z+1, y not in Z: c (2)
      y in 2Z, x not in Z: b (1)
      y in 2Z+1, x not in Z: d (3)
    Squares (floor(x), floor(y)) = (ix, iy):
      (ix + iy) even: FRONT ('p'-face). Boundary CCW:
        If (ix, iy) = (0,0) mod 2: 2(0,0), 3(1,0), 4(1,1), 1(0,1).
          edges: W=a(0), S=b(1), E=c(2), N=d(3). CCW = a->b->c->d->a (p_2, p_3, p_4, p_1).
        If (ix, iy) = (1,1) mod 2: 4(1,1), 1(2,1), 2(2,2), 3(1,2).
          edges: W=c(2), S=d(3), E=a(0), N=b(1). CCW = c->d->a->b->c (p_4, p_1, p_2, p_3).
      (ix + iy) odd: BACK ('q'-face). Boundary CCW:
        If (ix, iy) = (1,0) mod 2: 3(1,0), 2(2,0), 1(2,1), 4(1,1).
          edges: W=c(2), S=b(1), E=a(0), N=d(3). CCW = c->b->a->d->c (q_3, q_2, q_1, q_4).
        If (ix, iy) = (0,1) mod 2: 1(0,1), 4(1,1), 3(1,2), 2(0,2).
          edges: W=a(0), S=d(3), E=c(2), N=b(1). CCW = a->d->c->b->a (q_1, q_4, q_3, q_2).
    """
    from math import gcd
    assert gcd(abs(p), abs(q)) == 1
    if q < 0 or (q == 0 and p < 0):
        p, q = -p, -q
    # One primitive period of straight line of slope p/q on S^2 \ 4 = T^2 / (-1):
    # Lift on T^2 = R^2 / (2Z)^2 has vector (2q, 2p) (Wait: if p+q odd, (q, p) doesn't preserve checkerboard,
    # Wait: if (q, p) has q even, p odd: (0, 1) -> (x, y+1) sends (0,0)=2 to (0,1)=1! On T^2 period is (2q, 2p)!
    # Under (-1) quotient, a line missing Z^2 at offset (x0, y0) hits (-x0, -y0) mod 2Z if (2*x0, 2*y0) in Z(q, p) + (2Z)^2,
    # otherwise its image in S^2 \ 4 is a simple closed curve of T^2-length (2q, 2p) -> wait: #crossings = 2(|p| + |q|)!
    # Check r(0/1): (q, p) = (1, 0), offset (0, 0.5) -> crosses x=0 (a) and x=1 (c): 2*(0+1) = 2 crossings!
    # Check r(1/0): (q, p) = (0, 1), offset (0.5, 0) -> crosses y=0 (b) and y=1 (d): 2*(1+0) = 2 crossings!
    # Check r(1/1): (q, p) = (1, 1), offset (0, 0.5) -> crosses a, d, c, b: 2*(1+1) = 4 crossings!
    # Check r(1/2): (q, p) = (2, 1), offset (0, 0.3) -> 2*(1+2) = 6 crossings!
    # Pick offset (x0, y0) = (0.0, 0.37) if q != 0 else (0.37, 0.0), check no lattice point on line!
    # Actually solve p*x0 - q*y0 = c not in Z, say c = 0.37!
    if q != 0:
        x0, y0 = 0.0, -0.37 / q
    else:
        x0, y0 = 0.37 / p, 0.0

    # Find all crossing times t in [0, 2) where x0 + t*q in Z or y0 + t*p in Z
    events = []
    # x crossings: x0 + t*q = k
    if q > 0:
        import math
        kmin = math.floor(x0) + 1
        kmax = math.ceil(x0 + 2 * q) - 1
        for k in range(kmin, kmax + 1):
            t = (k - x0) / q
            if 0 <= t < 2:
                events.append((t, "x", k))
    if p != 0:
        import math
        if p > 0:
            kmin, kmax = math.floor(y0) + 1, math.ceil(y0 + 2 * p) - 1
        else:
            kmin, kmax = math.floor(y0 + 2 * p) + 1, math.ceil(y0) - 1
        for k in range(kmin, kmax + 1):
            t = (k - y0) / p
            if 0 <= t < 2:
                events.append((t, "y", k))
    events.sort()
    assert len(events) == 2 * (abs(p) + abs(q)), f"got {len(events)} for {p}/{q}"

    def edge_id(axis, k):
        if axis == "x":
            return 0 if (k % 2 == 0) else 2
        return 1 if (k % 2 == 0) else 3

    segs = []
    m = len(events)
    for idx in range(m):
        t1, ax1, k1 = events[idx]
        t2, ax2, k2 = events[(idx + 1) % m]
        if idx == m - 1:
            tm = (t1 + t2 + 2.0) / 2.0
        else:
            tm = (t1 + t2) / 2.0
        import math
        ix = math.floor(x0 + tm * q)
        iy = math.floor(y0 + tm * p)
        u_id = edge_id(ax1, k1)
        v_id = edge_id(ax2, k2)
        if (ix + iy) % 2 == 0:
            typ = "p"
            L = (v_id - u_id) % 4
        else:
            typ = "q"
            L = (u_id - v_id) % 4
        assert L in (1, 2, 3), f"bad L={L} at {p}/{q} idx={idx}"
        segs.append((idx, u_id, typ, L, (idx + 1) % m, v_id))
    return build_type_d_from_segments(segs)


def build_in_pq(p: int, q: int, n: int, pair: int):
    """Build exact curved type D structure for i_n(p/q; P) where pair=0 or 1 selects
    which of the two parallel lattice lines through punctures in R^2 / (2Z)^2!
    Line passes through (0,0) and (q,p) (pair=0), or shifted by (1,0) or (0,1) (pair=1).
    Let's verify:
      - slope 0/1: (q,p)=(1,0). pair=0 passes through (0,0)=2, (1,0)=3 -> {2,3} (b_n)!
                                pair=1 passes through (0,1)=1, (1,1)=4 -> {1,4} (d_n)!
      - slope 1/0: (q,p)=(0,1). pair=0 passes through (0,0)=2, (0,1)=1 -> {1,2}!
                                pair=1 passes through (1,0)=3, (1,1)=4 -> {3,4}!
      - slope 1/1: (q,p)=(1,1). pair=0 passes through (0,0)=2, (1,1)=4 -> {2,4}!
                                pair=1 passes through (1,0)=3, (0,1)=1 -> {1,3}!
    Let's also check which punctures lie on the line and return the pair name!
    """
    from math import gcd, floor
    assert gcd(abs(p), abs(q)) == 1
    if q < 0 or (q == 0 and p < 0):
        p, q = -p, -q
    # Find base point (bx, by) on pair=0 or pair=1
    if pair == 0:
        bx, by = 0, 0
    else:
        # Pick shift in {0,1}^2 NOT parallel to (q, p) mod 2
        if (q % 2, p % 2) != (1, 0):
            bx, by = 1, 0
        else:
            bx, by = 0, 1

    def punc_name(x, y):
        return {(0, 0): 2, (1, 0): 3, (1, 1): 4, (0, 1): 1}[(x % 2, y % 2)]

    p_pair = tuple(sorted({punc_name(bx, by), punc_name(bx + q, by + p)}))

    # Normal vector pointing "above" (left of (q,p)): (-p, q)
    nx, ny = -p, q
    eps = 0.01 / ((abs(p) + abs(q) + 1) ** 2)
    # Curve travels along top side (+eps) for s in [0, 2n], crosses the line at s=2n to bottom (-eps),
    # travels along bottom side (-eps) for s in [2n, 4n], crosses at s=4n back to top (+eps)!
    # Wait: check crossings at s = 0.5 and s = 2n + 0.5!
    # At s=0.5, point is (bx + 0.5*q, by + 0.5*p). Since gcd(p,q)=1, it misses Z^2!
    # In fact, between s=0.5 and s=2n+0.5, the line crosses grid edges at:
    #   x = bx + k (k = 1..2n*q) and y = by + k (k between 0 and 2n*p), plus at s=0.5..2n+0.5.
    # Let's trace piecewise linear path:
    #   P_start = (bx + 0.5*q - eps*nx, by + 0.5*p - eps*ny)  (bottom)
    #   P_0     = (bx + 0.5*q + eps*nx, by + 0.5*p + eps*ny)  (top)
    #   P_1     = (bx + (2n+0.5)*q + eps*nx, by + (2n+0.5)*p + eps*ny) (top)
    #   P_2     = (bx + (2n+0.5)*q - eps*nx, by + (2n+0.5)*p - eps*ny) (bottom)
    #   P_3     = (bx + (4n+0.5)*q - eps*nx, by + (4n+0.5)*p - eps*ny) (bottom) ≡ P_start mod (2Z)^2!
    # Notice P_3 - P_start = (4n*q, 4n*p) in (2Z)^2!
    def seg_crossings(p1, p2):
        x1, y1 = p1
        x2, y2 = p2
        dx, dy = x2 - x1, y2 - y1
        evs = []
        if dx != 0:
            lo, hi = (floor(x1) + 1, floor(x2)) if dx > 0 else (floor(x2) + 1, floor(x1))
            for k in range(lo, hi + 1):
                t = (k - x1) / dx
                if 0 < t < 1:
                    evs.append((t, "x", k))
        if dy != 0:
            lo, hi = (floor(y1) + 1, floor(y2)) if dy > 0 else (floor(y2) + 1, floor(y1))
            for k in range(lo, hi + 1):
                t = (k - y1) / dy
                if 0 < t < 1:
                    evs.append((t, "y", k))
        evs.sort()
        return [(x1 + t * dx, y1 + t * dy, ax, k) for t, ax, k in evs]

    s0 = 0.23 / (abs(p) + abs(q) + 1)
    pts = [
        (bx + s0 * q - eps * nx, by + s0 * p - eps * ny),
        (bx + s0 * q + eps * nx, by + s0 * p + eps * ny),
        (bx + (2 * n + s0) * q + eps * nx, by + (2 * n + s0) * p + eps * ny),
        (bx + (2 * n + s0) * q - eps * nx, by + (2 * n + s0) * p - eps * ny),
        (bx + (4 * n + s0) * q - eps * nx, by + (4 * n + s0) * p - eps * ny),
    ]
    crossings = []
    for i in range(4):
        crossings.extend(seg_crossings(pts[i], pts[i + 1]))

    def edge_id(axis, k):
        if axis == "x":
            return 0 if (k % 2 == 0) else 2
        return 1 if (k % 2 == 0) else 3

    # Remove consecutive backtracking crossings around the same edge (if any) - shouldn't happen for small eps!
    m = len(crossings)
    segs = []
    for idx in range(m):
        x1, y1, ax1, k1 = crossings[idx]
        x2, y2, ax2, k2 = crossings[(idx + 1) % m]
        if idx == m - 1:
            x2 -= 4 * n * q
            y2 -= 4 * n * p
        ix, iy = floor((x1 + x2) / 2.0), floor((y1 + y2) / 2.0)
        u_id, v_id = edge_id(ax1, k1), edge_id(ax2, k2)
        if (ix + iy) % 2 == 0:
            typ, L = "p", (v_id - u_id) % 4
        else:
            typ, L = "q", (u_id - v_id) % 4
        assert L in (1, 2, 3), f"backtrack at {p}/{q} n={n} pair={pair} idx={idx}: ({ax1},{k1})->({ax2},{k2}) square ({ix},{iy})"
        segs.append((idx, u_id, typ, L, (idx + 1) % m, v_id))
    return p_pair, build_type_d_from_segments(segs)


def check_r_local_system(p, q, X_rows):
    """Replace each generator of r(p/q) with F_2^k and put X on one arrow (X^{-1} on opposite arrow)."""
    idems, arrows = build_r_pq(p, q)
    k = len(X_rows)
    # Compute X^{-1} mod 2
    def inv_mod2(M):
        n = len(M)
        aug = [M[i][:] + [1 if i == j else 0 for j in range(n)] for i in range(n)]
        for col in range(n):
            piv = next(r for r in range(col, n) if aug[r][col])
            aug[col], aug[piv] = aug[piv], aug[col]
            for r in range(n):
                if r != col and aug[r][col]:
                    aug[r] = [aug[r][j] ^ aug[col][j] for j in range(2 * n)]
        return [row[n:] for row in aug]
    Xinv = inv_mod2(X_rows)
    new_idems = []
    for x in idems:
        new_idems.extend([x] * k)
    new_arrows = []
    for u, v, el in arrows:
        if u == 0 and v == 1:
            mat = X_rows
        elif u == 1 and v == 0:
            mat = Xinv
        else:
            mat = [[1 if i == j else 0 for j in range(k)] for i in range(k)]
        for i in range(k):
            for j in range(k):
                if mat[i][j]:
                    new_arrows.append((u * k + i, v * k + j, el))
    return new_idems, new_arrows


def main():
    print("=== Test A: Exact slopes i_n(p/q; P) vs i_m(p/q; P/Q) and transverse slopes! ===")
    # Check slope 1/1, 1/2, 2/1
    for p, q in [(0, 1), (1, 0), (1, 1), (1, 2)]:
        pp0, c0 = build_in_pq(p, q, 1, 0)
        pp1, c1 = build_in_pq(p, q, 1, 1)
        print(f"\n--- Slope {p}/{q}: pair0={pp0} ({len(c0[0])} gens), pair1={pp1} ({len(c1[0])} gens) ---")
        # Find balanced weightings w where c0, c1 are admissible
        for w in [(1, -1, 1, -1), (1, 1, -1, -1), (1, -1, -1, 1)]:
            try:
                d0, a0 = check_curved_type_d(f"i1({p}/{q};{pp0})", *c0, alex_weights=w)
                d1, a1 = check_curved_type_d(f"i1({p}/{q};{pp1})", *c1, alex_weights=w)
            except AssertionError as e:
                print(f"  w={w}: err {e}")
                continue
            same_st, df, _ = compute_mor_exact_stable(*c0, d0, a0, *c0, d0, a0, max_len=10, alex_weights=w)
            opp_st, _, _ = compute_mor_exact_stable(*c0, d0, a0, *c1, d1, a1, max_len=10, alex_weights=w)
            print(f"  w={w}: SAME={fmt(same_st)} | OPP={fmt(opp_st)}")

    print("\n=== Test B: Transverse slopes i_n(p1/q1; P) vs i_m(p2/q2; Q vs Q') for ALL balanced w! ===")
    pairs_to_test = [
        ((0, 1), 1, (1, 0), 1),
        ((0, 1), 1, (1, 1), 1),
        ((0, 1), 1, (1, 2), 1),
        ((0, 1), 2, (1, 1), 1),
        ((1, 1), 1, (1, -1), 1),
    ]
    for (p1, q1), n, (p2, q2), m in pairs_to_test:
        pp1, c1 = build_in_pq(p1, q1, n, 0)
        qpa, c2a = build_in_pq(p2, q2, m, 0)
        qpb, c2b = build_in_pq(p2, q2, m, 1)
        det = abs(p1 * q2 - p2 * q1)
        print(f"\n  i_{n}({p1}/{q1}; {pp1}) vs i_{m}({p2}/{q2}; {qpa} vs {qpb}), det={det}:")
        for w in [(1, -1, 1, -1), (1, 1, -1, -1), (1, -1, -1, 1)]:
            d1, a1 = check_curved_type_d("c1", *c1, alex_weights=w)
            d2a, a2a = check_curved_type_d("c2a", *c2a, alex_weights=w)
            d2b, a2b = check_curved_type_d("c2b", *c2b, alex_weights=w)
            sa, _, _ = compute_mor_exact_stable(*c1, d1, a1, *c2a, d2a, a2a, max_len=8, alex_weights=w)
            sb, _, _ = compute_mor_exact_stable(*c1, d1, a1, *c2b, d2b, a2b, max_len=8, alex_weights=w)
            print(f"    w={w}: rk={sum(sa.values())}/{sum(sb.values())} equal={sa == sb}")
            if sa != sb:
                print(f"      Q={qpa}: {fmt(sa)}")
                print(f"      Q'={qpb}: {fmt(sb)}")

    print("\n=== Test C: Missing Lemma B — r_X(0/1) vs r_Y(0/1) for non-self-inverse X! ===")
    # Order-3 matrix in GL(2, F_2): X = [[0,1],[1,1]], X^{-1} = [[1,1],[1,0]] (NOTE: X and X^{-1} ARE similar in GL(2,F_2)!)
    # Order-7 matrix in GL(3, F_2): X companion of x^3 + x + 1; X^{-1} has char poly x^3 + x^2 + 1 != x^3 + x + 1!!
    # So X is NOT similar to X^{-1} in GL(3, F_2)!!
    X3 = [[0, 0, 1], [1, 0, 1], [0, 1, 0]]  # char poly x^3 + x + 1
    X3_inv = [[1, 1, 0], [0, 0, 1], [1, 0, 0]]  # char poly x^3 + x^2 + 1
    # Check X3 * X3_inv = I mod 2
    for i in range(3):
        for j in range(3):
            assert sum(X3[i][k] * X3_inv[k][j] for k in range(3)) % 2 == (1 if i == j else 0)
    rX = check_r_local_system(0, 1, X3)
    rXinv = check_r_local_system(0, 1, X3_inv)
    w = (1, -1, 1, -1)
    dX, aX = check_curved_type_d("rX", *rX, alex_weights=w)
    dXi, aXi = check_curved_type_d("rXinv", *rXinv, alex_weights=w)
    h_same, _, _ = compute_mor_exact_stable(*rX, dX, aX, *rX, dX, aX, max_len=8, alex_weights=w)
    h_opp, _, _ = compute_mor_exact_stable(*rX, dX, aX, *rXinv, dXi, aXi, max_len=8, alex_weights=w)
    print(f"  X = companion(x^3+x+1) in GL(3,F_2), X^-1 = companion(x^3+x^2+1) (NOT similar to X!):")
    print(f"  HF(r_X, r_X)    = {fmt(h_same)}  (expected 3*(1+d) = dim ker(I) = 3)")
    print(f"  HF(r_X, r_X^-1) = {fmt(h_opp)}  (expected dim ker(X^{-1} otimes X^{-1} - I) = 1*(1+d)!)")


if __name__ == "__main__":
    main()
