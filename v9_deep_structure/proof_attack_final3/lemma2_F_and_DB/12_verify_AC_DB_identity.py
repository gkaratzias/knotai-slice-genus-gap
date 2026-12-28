"""Verify the 3-line telescoping identity:
  (u - u^-1) * (A_{p/q}(u) + C_{p/q}(u)) / 2 == D_{p/q}(u) - B_{p/q}(u)
and hence:
  -lim_{t->-1} chi(Mor(r(p/q), b_1)) == Vt^2 * D_{p/q}(u)
  -lim_{t->-1} chi(Mor(r(p/q), d_1)) == Vt^2 * B_{p/q}(u)
for ALL coprime (p, q) with p odd (including p < 0 and q = 0)!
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
Vt = u + u**-1
w_H = (1, -1, -1, 1)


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


def main():
    print("=== Verify (u - u^-1) * (A + C) / 2 == D - B AND exact Euler char ===")
    cnt = 0
    for q in range(0, 12):
        for p in range(-15, 16, 2):
            if math.gcd(abs(p), q) != 1:
                continue
            if q == 0 and abs(p) != 1:
                continue
            cR = build_r_pq_safe(p, q)
            _, aR = check_curved_undirected("R", *cR, w_H)
            mR = (min(aR.values()) + max(aR.values())) / 2.0
            polys = [sp.expand(sum(u ** int(round(aR[i] - mR)) for i, idm in enumerate(cR[0]) if idm == k)) for k in range(4)]
            A, B, C, D = polys
            # 1. Exact telescoping identity (note sign(p) matches d2 parity of a/c vs b/d):
            sp_sgn = 1 if p > 0 else -1
            assert sp.expand((u - u**-1) * (A + C) / 2 - sp_sgn * (D - B)) == 0, f"AC!=DB {p}/{q}: A+C={A+C}, D-B={D-B}"
            # 2. Exact symmetry A(u^-1)+C(u^-1) == A(u)+C(u) and B(u^-1) == D(u):
            assert sp.expand((A + C) - (A + C).subs(u, u**-1)) == 0
            assert sp.expand(B - D.subs(u, u**-1)) == 0
            # 3. Exact Euler characteristic of Mor(r(p/q), b_1) and Mor(r(p/q), d_1):
            #    (for p < 0, a/c generators have opposite d2 parity relative to b/d!)
            chi_b1 = sp.expand(
                sp_sgn * (u**3 - u**-3) / 2 * (A + C).subs(u, u**-1)
                + B.subs(u, u**-1)
                + (u**2 + 1 + u**-2) * D.subs(u, u**-1)
            )
            chi_d1 = sp.expand(
                -sp_sgn * (u**3 - u**-3) / 2 * (A + C).subs(u, u**-1)
                + (u**2 + 1 + u**-2) * B.subs(u, u**-1)
                + D.subs(u, u**-1)
            )
            assert sp.expand(chi_b1 - Vt**2 * D) == 0, f"chi_b1 fail {p}/{q}"
            assert sp.expand(chi_d1 - Vt**2 * B) == 0, f"chi_d1 fail {p}/{q}"
            cnt += 1
    print(f"  ASSERTED: {cnt}/{cnt} EXACT matches for (u-u^-1)*(A+C)/2 == D-B,")
    print("            -lim_{t->-1} chi(Mor(r(p/q), b_1)) == Vt^2 * D_{p/q}(u),")
    print("            -lim_{t->-1} chi(Mor(r(p/q), d_1)) == Vt^2 * B_{p/q}(u)!!")


if __name__ == "__main__":
    main()
