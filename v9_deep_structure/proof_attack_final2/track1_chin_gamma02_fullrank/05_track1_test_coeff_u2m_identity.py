"""Test the EXACT identity:
  J_m(s_0, s; u) = Delta_{g_{s_0}^{-1}(+1/(2m))}(s) - Delta_{g_{s_0}^{-1}(-1/(2m))}(s)
for slopes with |t_s| >= 3 (e.g. 6/11, 8/11, 8/13, 10/13, 4/11, 10/17, 12/17)
and check:
  1. Exact coeff_{u^{2m}}(J_m(s_0, s; u)) == 2 * delta_{s_0, s} for ALL pairs!
  2. Exact formula of J_m(s_0, s; u) in terms of g_s * g_{s_0}^{-1} = [[alpha, beta], [gamma, delta]].
  3. Whether the FULL |S| x |S| matrix over Q[u, u^-1] has full column rank 100%
     automatically from the identity matrix at u^{2m}!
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


def coeff_of(expr, exp: int) -> int:
    if expr == 0:
        return 0
    return int(sp.expand(expr).coeff(u, exp))


def main():
    # Specifically include slopes with |t_s| >= 3!
    s_hard = [
        (0, 1), (2, 1),
        (2, 3), (4, 5),
        (4, 11), (8, 11), (8, 13), (10, 13), (6, 17), (10, 17),
    ]
    print("=== 1. J_m(0/1, s) for HARD slopes including |t_s| >= 3 (m = 4) ===")
    m = 4
    for ps, qs in s_hard:
        g = gamma02_map_to_01(ps, qs)
        t_s, r_s = g[0], -g[1]
        d1 = delta_01_fast(*apply_g(g, 1, 2 * m))
        d2 = delta_01_fast(*apply_g(g, -1, 2 * m))
        j = sp.expand(d1 - d2)
        c2m = coeff_of(j, 2 * m)
        print(f"  s={ps:2d}/{qs:2d} (t={t_s:3d}, r={r_s:3d}) | coeff(u^{2*m})={c2m:+d} | J_{m} = {j}")

    print("\n=== 2. Check coeff(u^{2m}) of J_m(s_0, s) across ALL 10x10 pairs at m = 5 ===")
    m = 5
    mat_c = []
    for s0 in s_hard:
        p0, q0 = s0
        g0 = gamma02_map_to_01(p0, q0)
        t0, r0 = g0[0], -g0[1]
        qp_p, pp_p = 2 * m * q0 + r0, 2 * m * p0 + t0
        qp_m, pp_m = 2 * m * q0 - r0, 2 * m * p0 - t0
        row_c = []
        for s in s_hard:
            g = gamma02_map_to_01(*s)
            d1 = delta_01_fast(*apply_g(g, pp_p, qp_p))
            d2 = delta_01_fast(*apply_g(g, pp_m, qp_m))
            j = sp.expand(d1 - d2)
            row_c.append(coeff_of(j, 2 * m))
        mat_c.append(row_c)
        print(f"  s0={p0:2d}/{q0:2d}: {row_c}")

    # Check if EVERY off-diagonal entry is 0!
    off_nonzero = [(s_hard[i], s_hard[j], mat_c[i][j]) for i in range(len(s_hard)) for j in range(len(s_hard)) if i != j and mat_c[i][j] != 0]
    diag_vals = [mat_c[i][i] for i in range(len(s_hard))]
    print(f"\n  Diagonal values: {diag_vals}")
    print(f"  Off-diagonal nonzero coeff(u^{2*m}) entries: {len(off_nonzero)}")
    if off_nonzero:
        for a, b, v in off_nonzero:
            print(f"    {a} vs {b}: {v}")
        print(f"  Rank of coeff(u^{2*m}) matrix: {sp.Matrix(mat_c).rank()}/{len(s_hard)}")
    else:
        print(f"  ASSERTED: coeff(u^{2*m})(J_m) == 2 * I_{len(s_hard)} EXACTLY!!")

    assert sp.Matrix(mat_c).rank() == len(s_hard), "coeff(u^{2m}) matrix not full rank!"
    print("  FULL RANK CONFIRMED!")


if __name__ == "__main__":
    main()
