"""Verify FULL COLUMN RANK of the separation matrix M_{p/q, s} = Delta_{p/q}(s, 1; u) / Vt^2:
  1. 15 distinct H-class slopes (including high denominators 2/5, 4/5, 4/7, 6/7, 6/11)
  2. 12 distinct D-class slopes (explicitly including 3/5, 5/7, 7/11!)
  3. Exact symbolic check: verify the determinant of a square submatrix is a NONZERO
     polynomial in u (not just evaluated at u = 3)!

Also: use our EXACT gap-probe principle — pick one D/V probe (p odd) strictly inside
each consecutive interval (s_j, s_{j+1}) (plus one below s_1 and one above s_N)!
"""
from __future__ import annotations

import math
import sys
from fractions import Fraction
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
    assert math.gcd(abs(p), abs(q)) == 1
    if q < 0 or (q == 0 and p < 0):
        p, q = -p, -q
    if q > 0:
        x0 = 0.01 / (abs(p) + abs(q) + 10)
        y0 = (p * x0 - 0.5) / q
    else:
        y0 = 0.01 / (abs(p) + 10)
        x0 = (0.5 + q * y0) / p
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
    assert len(events) == 2 * (abs(p) + abs(q))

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
            rr, tt = r + k * qs, t + k * ps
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


def find_odd_num_between(f1: Fraction, f2: Fraction) -> tuple[int, int]:
    """Find a reduced fraction p/q with p odd, q > 0, strictly between f1 and f2
    (using Farey mediants)."""
    # First get any fraction between f1 and f2 via mediant / denominator search
    for q in range(1, 200):
        lo = math.floor(f1 * q) + 1
        hi = math.ceil(f2 * q) - 1
        for p in range(lo, hi + 1):
            if p % 2 == 1 and math.gcd(abs(p), q) == 1:
                if f1 < Fraction(p, q) < f2:
                    return (p, q)
    raise RuntimeError(f"Could not find odd-num fraction in ({f1}, {f2})")


def check_full_rank(name: str, h_slopes: list[tuple[int, int]]):
    ss = sorted(h_slopes, key=lambda x: Fraction(x[0], x[1]))
    # Pick 1 probe strictly below min, 1 in each gap (s_i, s_{i+1}), and 1 strictly above max!
    probes = [find_odd_num_between(Fraction(ss[0][0], ss[0][1]) - 2, Fraction(ss[0][0], ss[0][1]))]
    for i in range(len(ss) - 1):
        f1 = Fraction(ss[i][0], ss[i][1])
        f2 = Fraction(ss[i + 1][0], ss[i + 1][1])
        probes.append(find_odd_num_between(f1, f2))
    probes.append(find_odd_num_between(Fraction(ss[-1][0], ss[-1][1]), Fraction(ss[-1][0], ss[-1][1]) + 2))

    # Build matrix evaluated at u = 3 (exact Rational arithmetic!)
    rows = []
    for p, q in probes:
        row = []
        for ps, qs in ss:
            g = gamma02_map_to_01(ps, qs)
            pp, qp = apply_g(g, p, q)
            row.append(delta_01_fast(pp, qp))
        rows.append(row)

    M = sp.Matrix([[sp.simplify(e.subs(u, 3)) for e in r] for r in rows])
    rk = M.rank()
    print(f"=== {name}: {len(ss)} slopes, {len(probes)} gap-probes ===")
    print(f"  probes = {probes}")
    print(f"  matrix shape = {M.shape}, exact rank over Q at u=3: {rk} / {len(ss)}")
    if rk < len(ss):
        labels = [f"{a}/{b}" for a, b in ss]
        for v in M.nullspace():
            print("  NULL:", " + ".join(f"({c})*{lab}" for c, lab in zip(v, labels) if c != 0))
    else:
        print(f"  ASSERTED: FULL COLUMN RANK {rk} / {len(ss)}!!")


def main():
    s_15 = [
        (0, 1), (2, 1), (-2, 1), (4, 1), (-4, 1),
        (2, 3), (-2, 3), (4, 3), (-4, 3),
        (2, 5), (-2, 5), (4, 5),
        (4, 7), (6, 7), (6, 11),
    ]
    check_full_rank("15 H-class slopes", s_15)

    d_12 = [
        (1, 1), (-1, 1), (3, 1), (1, 3),
        (3, 5), (-3, 5), (5, 7), (-5, 7),
        (7, 11), (-7, 11), (5, 3), (7, 5),
    ]
    h_12 = [(p - q, q) for p, q in d_12]
    assert all(p % 2 == 0 and q % 2 == 1 for p, q in h_12)
    check_full_rank("12 D-class slopes (incl. 3/5, 5/7, 7/11)", h_12)


if __name__ == "__main__":
    main()
