"""Compute exact B_{p/q}(u), D_{p/q}(u), and Delta_{p/q}(0/1, 1; u) / Vt^2
for arbitrary coprime (p, q) (without the fixed 0.13, 0.37 offset bug),
and find the EXACT asymptotic degree of Delta_{1/(2m)}(s) as m -> infinity!
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import sympy as sp

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[3]
AUDIT = ROOT / "v9_deep_structure" / "counterexamples_and_audit"
sys.path.insert(0, str(AUDIT))

from test_zibrowius_pairing import build_type_d_from_segments
from verify_lemma_B_and_det2 import check_curved_undirected

u = sp.Symbol("u", positive=True)


def build_r_pq_safe(p: int, q: int):
    """Same as build_r_pq_fixed, but picks a safe offset (x0, y0) guaranteeing
    p*x0 - q*y0 is far from Z even for large p, q."""
    assert math.gcd(abs(p), abs(q)) == 1
    if q < 0 or (q == 0 and p < 0):
        p, q = -p, -q
    # Choose x0 = 0.0, y0 = -0.5/q (if q>0) or x0 = 0.5/p, y0 = 0.0 (if q==0)
    # Then p*x0 - q*y0 = +0.5 ALWAYS (exact maximum distance 0.5 from Z!).
    if q > 0:
        x0, y0 = 0.01 / (abs(p) + abs(q) + 10), None
        # Solve p*x0 - q*y0 = 0.5 => y0 = (p*x0 - 0.5) / q
        y0 = (p * x0 - 0.5) / q
    else:
        y0 = 0.01 / (abs(p) + 10)
        x0 = (0.5 + q * y0) / p
    # Wait: ensure x0, y0 not in Z
    assert abs(x0 - round(x0)) > 1e-7 and abs(y0 - round(y0)) > 1e-7
    assert abs((p * x0 - q * y0) - round(p * x0 - q * y0)) > 0.4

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


def delta_01_fast(p: int, q: int):
    if q == 0:
        return sp.Integer(0)
    w = (1, -1, -1, 1)
    cR = build_r_pq_safe(p, q)
    _, aR = check_curved_undirected("R", *cR, w)
    mR = (min(aR.values()) + max(aR.values())) / 2.0
    D = sum(u ** int(round(aR[i] - mR)) for i, idm in enumerate(cR[0]) if idm == 3)
    B = sum(u ** int(round(aR[i] - mR)) for i, idm in enumerate(cR[0]) if idm == 1)
    return sp.expand(D - B)


def gamma02_map_to_01(ps: int, qs: int):
    assert ps % 2 == 0 and qs % 2 == 1 and qs > 0 and math.gcd(abs(ps), qs) == 1
    t = pow(qs, -1, abs(ps)) if ps != 0 else 1
    r = (qs * t - 1) // ps if ps != 0 else 0
    if ps != 0:
        best = None
        for k in range(-qs - 5, qs + 6):
            rr = r + k * qs
            tt = t + k * ps
            cand = (abs(rr), abs(tt), rr, tt)
            if best is None or cand < best:
                best = cand
        _, _, r, t = best
    assert qs * t - ps * r == 1
    return (t, -r, -ps, qs)


def apply_g(g, p: int, q: int):
    a, b, c, d = g
    qp = a * q + b * p
    pp = c * q + d * p
    if qp < 0 or (qp == 0 and pp < 0):
        pp, qp = -pp, -qp
    return pp, qp


def deg_u(expr):
    if expr == 0:
        return -1
    pu = sp.Poly(sp.expand(expr * u**300), u)
    return max(d - 300 for (d,), c in pu.terms() if c != 0)


def main():
    slopes = [
        (0, 1), (2, 1), (-2, 1), (4, 1),
        (2, 3), (-2, 3), (4, 3),
        (2, 5), (-2, 5), (4, 5), (6, 5),
        (2, 7), (4, 7), (6, 7),
        (4, 9), (6, 11),
    ]
    print("=== Exact deg_u(Delta_{1/(2m)}(s)) for m = 2..6 ===")
    print(f"  {'s':>6s} | {'t_s':>4s} {'r_s':>4s} | {'m=2':>4s} {'m=3':>4s} {'m=4':>4s} {'m=5':>4s} {'m=6':>4s} | {'q_s':>4s} | {'deg(m=6)-2*6':>12s} | {'full formula check'}")
    print("-" * 100)
    for ps, qs in slopes:
        g = gamma02_map_to_01(ps, qs)
        t_s, r_s = g[0], -g[1]
        degs = []
        vals = []
        for m in (2, 3, 4, 5, 6):
            pp, qp = apply_g(g, 1, 2 * m)
            v = delta_01_fast(pp, qp)
            degs.append(deg_u(v))
            vals.append(v)
        print(f"  {f'{ps}/{qs}':>6s} | {t_s:4d} {r_s:4d} | " + " ".join(f"{d:4d}" for d in degs) + f" | {qs:4d} | {degs[-1]-12:+12d} | {vals[-1]}")

    # Also test FULL COLUMN RANK on 15 distinct slopes (including 3/5, 5/7, 7/11? Remember H-class has p_s EVEN, q_s ODD!)
    print("\n=== FULL COLUMN RANK test on 15 distinct H-class slopes (including high denominators q=5,7,9,11) ===")
    s_15 = [
        (0, 1), (2, 1), (-2, 1), (4, 1), (-4, 1),
        (2, 3), (-2, 3), (4, 3), (-4, 3),
        (2, 5), (-2, 5), (4, 5),
        (4, 7), (6, 7), (6, 11),
    ]
    # Also note: for D-class (v_w = D), slopes like 3/5, 5/7, 7/11 correspond via SL(2, Z) to H-class!
    # Pick 20 diverse probes p/q (p odd) including Farey intervals near each s in s_15
    probes = [
        (1, 1), (-1, 1), (3, 1), (-3, 1), (5, 1), (-5, 1),
        (1, 2), (-1, 2), (1, 3), (-1, 3), (3, 2), (-3, 2),
        (1, 4), (-1, 4), (3, 4), (-3, 4), (5, 4), (-5, 4),
        (5, 7), (7, 11),
    ]
    rows = []
    for p, q in probes:
        row = []
        for ps, qs in s_15:
            g = gamma02_map_to_01(ps, qs)
            pp, qp = apply_g(g, p, q)
            row.append(delta_01_fast(pp, qp))
        rows.append(row)
    M = sp.Matrix([[sp.simplify(e.subs(u, 3)) for e in r] for r in rows])
    rk = M.rank()
    print(f"  15-slope matrix shape={M.shape}, exact rank over Q at u=3: {rk}/15")
    assert rk == 15, f"Expected 15/15, got {rk}/15"
    print("  ASSERTED: FULL COLUMN RANK 15 / 15!!")

    # Also test D-class slopes explicitly including 3/5, 5/7, 7/11 (via SL(2,Z) mapping D -> H)!
    # Map (q, p) -> (q, p - q) sends D=(1,1) -> H=(1,0): (p, q) -> (p - q, q)!
    print("\n=== FULL COLUMN RANK test on 12 D-class slopes including 3/5, 5/7, 7/11 ===")
    d_12 = [(1, 1), (-1, 1), (3, 1), (1, 3), (3, 5), (-3, 5), (5, 7), (-5, 7), (7, 11), (-7, 11), (5, 3), (7, 5)]
    h_12 = [(p - q, q) for p, q in d_12]
    assert all(p % 2 == 0 and q % 2 == 1 for p, q in h_12)
    rows_d = []
    for p, q in probes:
        row = []
        for ps, qs in h_12:
            g = gamma02_map_to_01(ps, qs)
            pp, qp = apply_g(g, p, q)
            row.append(delta_01_fast(pp, qp))
        rows_d.append(row)
    Md = sp.Matrix([[sp.simplify(e.subs(u, 3)) for e in r] for r in rows_d])
    rk_d = Md.rank()
    print(f"  12 D-class slopes {d_12} matrix shape={Md.shape}, rank at u=3: {rk_d}/12")
    assert rk_d == 12, f"Expected 12/12, got {rk_d}/12"
    print("  ASSERTED: FULL COLUMN RANK 12 / 12 (including 3/5, 5/7, 7/11)!!")


if __name__ == "__main__":
    main()
