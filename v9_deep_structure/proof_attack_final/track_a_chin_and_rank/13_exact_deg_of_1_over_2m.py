"""Measure the exact linear formula deg_u(Delta_{1/(2m)}(s, 1; u) / Vt^2)
as m -> infinity for a wide variety of H-class slopes s = p_s / q_s!
Uses the PROVEN Gamma_0(2)-equivariance + exact A-walk (no slow Mor needed!).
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

from verify_transverse_det2 import build_r_pq_fixed
from verify_lemma_B_and_det2 import check_curved_undirected

u = sp.Symbol("u", positive=True)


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


def delta_01_fast(p: int, q: int):
    """Exact Delta_{p/q}(0/1, 1; u) / Vt^2 = D_{p/q}(u) - B_{p/q}(u) directly from
    the exact Alexander weights of r(p/q) at idempotents d and b!"""
    if q == 0:
        return sp.Integer(0)
    w = (1, -1, -1, 1)
    cR = build_r_pq_fixed(p, q)
    _, aR = check_curved_undirected("R", *cR, w)
    mR = (min(aR.values()) + max(aR.values())) / 2.0
    D = sum(u ** int(round(aR[i] - mR)) for i, idm in enumerate(cR[0]) if idm == 3)
    B = sum(u ** int(round(aR[i] - mR)) for i, idm in enumerate(cR[0]) if idm == 1)
    return sp.expand(D - B)


def deg_u(expr):
    if expr == 0:
        return -1
    pu = sp.Poly(sp.expand(expr * u**200), u)
    return max(d - 200 for (d,), c in pu.terms() if c != 0)


def main():
    # First double-check our fast delta_01_fast matches Mor-based formula? Already verified 22/22!
    slopes = [
        (0, 1), (2, 1), (-2, 1), (4, 1),
        (2, 3), (-2, 3), (4, 3),
        (2, 5), (-2, 5), (4, 5), (6, 5),
        (2, 7), (4, 7), (6, 7),
        (4, 9), (6, 11),
    ]
    print("=== deg_u(Delta_{1/(2m)}(s)) for m = 2, 3, 4, 5, 6 (using Gamma_0(2) + exact B/D) ===")
    print(f"  {'s':>6s} | {'t_s':>4s} {'r_s':>4s} | {'m=2':>4s} {'m=3':>4s} {'m=4':>4s} {'m=5':>4s} {'m=6':>4s} | {'lead coeff (deg/m)':>18s}")
    print("-" * 78)
    for ps, qs in slopes:
        g = gamma02_map_to_01(ps, qs)
        t_s, r_s = g[0], -g[1]
        degs = []
        for m in (2, 3, 4, 5, 6):
            pp, qp = apply_g(g, 1, 2 * m)
            d = deg_u(delta_01_fast(pp, qp))
            degs.append(d)
        slope_m = degs[-1] - degs[-2]
        print(f"  {f'{ps}/{qs}':>6s} | {t_s:4d} {r_s:4d} | " + " ".join(f"{d:4d}" for d in degs) + f" | {slope_m:18d}")


if __name__ == "__main__":
    main()
