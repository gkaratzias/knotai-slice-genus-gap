"""Mission 3: Test the ASYMPTOTIC JUMP MATRIX for FULL COLUMN RANK!

For any target H-class slope s_0 = p_0/q_0 in a finite set S, let
  g_{s_0}^{-1} = [[q_0, r_0], [p_0, t_0]] in Gamma_0(2)
and consider the two probes converging to s_0 from opposite sides:
  p_+/q_+ = g_{s_0}^{-1}(+1/(2m))  ->  (2m*q_0 + r_0, 2m*p_0 + t_0)
  p_-/q_- = g_{s_0}^{-1}(-1/(2m))  ->  (2m*q_0 - r_0, 2m*p_0 - t_0)

Define the jump:
  J_m(s_0, s; u) = Delta_{p_+/q_+}(s, 1; u)/Vt^2 - Delta_{p_-/q_-}(s, 1; u)/Vt^2.

At s = s_0:
  g_{s_0}(p_+/q_+) = +1/(2m) => +(u^{2m} - u^{-2m})
  g_{s_0}(p_-/q_-) = -1/(2m) => -(u^{2m} - u^{-2m})
  So |J_m(s_0, s_0; u)| = 2*(u^{2m} - u^{-2m})!

At ANY s != s_0:
  What is deg_u(J_m(s_0, s; u)) as m -> infinity?!
  IF deg_u(J_m(s_0, s; u)) < 2m (or J_m(s_0, s; u) == 0!) for all s != s_0 as m -> inf,
  then J_m is ASYMPTOTICALLY DIAGONAL DOMINANT and proves FULL COLUMN RANK
  for EVERY finite set S of distinct slopes in 1 page!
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


def deg_u(expr):
    if expr == 0:
        return -1
    pu = sp.Poly(sp.expand(expr * u**500), u)
    return max(d - 500 for (d,), c in pu.terms() if c != 0)


def main():
    # Include ALL the tough tie cases (same r_s/t_s)!
    # 0/1, 2/1, -2/1, 4/1 all share r_s/t_s = 0!
    # 2/3, 4/5 share r_s/t_s = 1!
    # 4/3, 6/5, 6/7, 4/7, 2/5, 6/11!
    tough = [
        (0, 1), (2, 1), (-2, 1), (4, 1),
        (2, 3), (-2, 3), (4, 3), (4, 5),
        (2, 5), (6, 5), (4, 7), (6, 7), (6, 11),
    ]
    print("=== 1. Asymptotic jump J_m(s_0=0/1, s) = Delta_{1/(2m)}(s) - Delta_{-1/(2m)}(s) ===")
    print("  Diagonal s_0=0/1 has J_m = 2*(u^{2m} - u^{-2m}), degree = 2m!")
    print(f"  {'s':>6s} | {'t_s':>3s} {'r_s':>3s} | {'m=2':>18s} | {'m=4':>18s} | {'m=6':>18s} | {'J_m(m=6) raw'}")
    print("-" * 115)
    for ps, qs in tough:
        g = gamma02_map_to_01(ps, qs)
        t_s, r_s = g[0], -g[1]
        info = []
        raw6 = None
        for m in (2, 4, 6):
            pp1, qp1 = apply_g(g, 1, 2 * m)
            pp2, qp2 = apply_g(g, -1, 2 * m)
            d1 = delta_01_fast(pp1, qp1)
            d2 = delta_01_fast(pp2, qp2)
            j = sp.expand(d1 - d2)
            if m == 6:
                raw6 = j
            info.append(f"d1={deg_u(d1):2d},j={deg_u(j):2d}")
        print(f"  {f'{ps}/{qs}':>6s} | {t_s:3d} {r_s:3d} | " + " | ".join(f"{x:>18s}" for x in info) + f" | {raw6}")

    print("\n=== 2. Check J_m(s_0, s) for s_0 = 2/3, s in {2/3, 4/5, 4/3, -2/3, 0/1, 2/1} (m=3, 5) ===")
    for s0 in [(2, 3), (4, 5), (2, 5), (6, 11)]:
        p0, q0 = s0
        g0 = gamma02_map_to_01(p0, q0)
        t0, r0 = g0[0], -g0[1]
        # g0^{-1} = [[q0, r0], [p0, t0]]
        print(f"\n  Target s_0 = {p0}/{q0} (g0^-1 = [[{q0},{r0}],[{p0},{t0}]]):")
        for m in (3, 5):
            # p_+/q_+ = g0^-1(1/(2m)), p_-/q_- = g0^-1(-1/(2m))
            qp_p, pp_p = 2 * m * q0 + r0, 2 * m * p0 + t0
            qp_m, pp_m = 2 * m * q0 - r0, 2 * m * p0 - t0
            row_info = []
            for s in tough:
                g = gamma02_map_to_01(*s)
                d_plus = delta_01_fast(*apply_g(g, pp_p, qp_p))
                d_minus = delta_01_fast(*apply_g(g, pp_m, qp_m))
                j = sp.expand(d_plus - d_minus)
                dj = deg_u(j)
                if s == s0:
                    assert dj == 2 * m and sp.expand(j - 2 * (u**(2 * m) - u**(-2 * m))) == 0 or sp.expand(j + 2 * (u**(2 * m) - u**(-2 * m))) == 0
                row_info.append(f"{s[0]}/{s[1]}:{dj}")
            print(f"    m={m} (diag deg={2*m}): " + ", ".join(row_info))

    print("\n=== 3. Check EXACT off-diagonal degree for J_m(s_0, s) at m = 4 for ALL pairs (s_0, s) in tough ===")
    m = 4
    N_rows = []
    max_off = -1
    bad_pairs = []
    for s0 in tough:
        p0, q0 = s0
        g0 = gamma02_map_to_01(p0, q0)
        t0, r0 = g0[0], -g0[1]
        qp_p, pp_p = 2 * m * q0 + r0, 2 * m * p0 + t0
        qp_m, pp_m = 2 * m * q0 - r0, 2 * m * p0 - t0
        row = []
        for s in tough:
            g = gamma02_map_to_01(*s)
            d_plus = delta_01_fast(*apply_g(g, pp_p, qp_p))
            d_minus = delta_01_fast(*apply_g(g, pp_m, qp_m))
            j = sp.expand(d_plus - d_minus)
            row.append(j)
            if s != s0:
                dj = deg_u(j)
                if dj > max_off:
                    max_off = dj
                if dj >= 2 * m:
                    bad_pairs.append((s0, s, dj, j))
        N_rows.append(row)
    print(f"  m={m}, diag deg = {2*m}, max off-diag deg = {max_off}")
    print(f"  Off-diag pairs with deg >= {2*m}: {len(bad_pairs)}")
    for b in bad_pairs[:10]:
        print(f"    {b[0]} vs {b[1]}: deg={b[2]} -> {b[3]}")
    M = sp.Matrix([[sp.simplify(e.subs(u, 3)) for e in r] for r in N_rows])
    rk = M.rank()
    print(f"  Square {len(tough)}x{len(tough)} jump matrix J_4 rank at u=3: {rk}/{len(tough)}")
    assert rk == len(tough), f"Expected full rank {len(tough)}, got {rk}"
    print("  ASSERTED: SQUARE JUMP MATRIX J_4 HAS FULL RANK!!")


if __name__ == "__main__":
    main()
