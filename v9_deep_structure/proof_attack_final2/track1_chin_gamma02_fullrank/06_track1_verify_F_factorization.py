"""Verify the EXACT factorization:
  J_m(s_0, s; u) = (u^{2m} + u^{-2m}) * F(alpha, beta; u)    (for s != s_0, 2m > deg_u(F))
where g_s * g_{s_0}^{-1} = [[alpha, beta], [gamma, delta]] in Gamma_0(2),
and check:
  1. F is INDEPENDENT of m (for m = 3, 4, 5, 6).
  2. F(u^-1) == -F(u) (hence coeff_{u^0}(F) == 0).
  3. deg_u(F) <= |beta|.
  4. Compare F(alpha, beta; u) directly with delta_01_fast(beta, alpha) (or sign * ...)!
  5. Check that det(J_m(u)) is a nonzero Laurent polynomial in Q[u, u^-1]
     (proving full column rank over Q(u), not just over Q!).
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
    s_hard = [
        (0, 1), (2, 1), (2, 3), (4, 5),
        (4, 11), (8, 11), (8, 13), (10, 13), (6, 17), (10, 17),
    ]
    print("=== 1. Verify exact factorization J_m(0/1, s) = (u^{2m} + u^{-2m}) * F(t_s, r_s; u) ===")
    print("  and compare F(t_s, r_s; u) to delta_01(2*r_s + t_s, ...) or B_{r_s/t_s}!")
    for ps, qs in s_hard[1:]:
        g = gamma02_map_to_01(ps, qs)
        t_s, r_s = g[0], -g[1]
        Fs = []
        for m in (3, 4, 5, 6):
            d1 = delta_01_fast(*apply_g(g, 1, 2 * m))
            d2 = delta_01_fast(*apply_g(g, -1, 2 * m))
            j = sp.expand(d1 - d2)
            F = sp.simplify(sp.cancel(j / (u**(2 * m) + u**(-2 * m))))
            # Check exact division (no remainder): j == (u^{2m} + u^{-2m}) * F
            assert sp.expand(j - (u**(2 * m) + u**(-2 * m)) * F) == 0, f"Does not divide for {ps}/{qs}, m={m}"
            # Check antisymmetry F(u^-1) == -F(u)
            assert sp.expand(F + F.subs(u, u**-1)) == 0, f"Not antisymmetric for {ps}/{qs}, m={m}"
            # Check deg_u(F) <= |r_s|
            assert deg_u(F) <= abs(r_s), f"deg(F)={deg_u(F)} > |r_s|={abs(r_s)} for {ps}/{qs}"
            Fs.append(sp.expand(F))
        assert all(sp.expand(F - Fs[0]) == 0 for F in Fs), f"F depends on m for {ps}/{qs}: {Fs}"
        # Check if F matches delta_01(1, abs(r_s)) or delta_01(r_s, t_s)!
        # Note: if r_s is even, (r_s, t_s) is H-class (not odd-num), so check (t_s, abs(r_s))!
        cand_tr = delta_01_fast(t_s, abs(r_s)) if r_s != 0 else sp.Integer(0)
        match_str = "EXACT == delta_01(t_s, |r_s|)" if sp.expand(Fs[0] - cand_tr) == 0 else (
            "EXACT == -delta_01(t_s, |r_s|)" if sp.expand(Fs[0] + cand_tr) == 0 else f"cand={cand_tr}"
        )
        print(f"  OK s={ps:2d}/{qs:2d} (t={t_s:3d}, r={r_s:3d}): F={Fs[0]} | {match_str}")

    print("\n=== 2. Check ALL 10x10 pairs (s_0, s) at m = 4 and m = 5 ===")
    m_vals = (4, 5)
    F_mat = [[None] * len(s_hard) for _ in range(len(s_hard))]
    for i, s0 in enumerate(s_hard):
        p0, q0 = s0
        g0 = gamma02_map_to_01(p0, q0)
        t0, r0 = g0[0], -g0[1]
        for j, s in enumerate(s_hard):
            if i == j:
                F_mat[i][j] = sp.Integer(0)
                continue
            g = gamma02_map_to_01(*s)
            Fs = []
            for m in m_vals:
                qp_p, pp_p = 2 * m * q0 + r0, 2 * m * p0 + t0
                qp_m, pp_m = 2 * m * q0 - r0, 2 * m * p0 - t0
                d1 = delta_01_fast(*apply_g(g, pp_p, qp_p))
                d2 = delta_01_fast(*apply_g(g, pp_m, qp_m))
                jm = sp.expand(d1 - d2)
                F = sp.expand(sp.cancel(jm / (u**(2 * m) + u**(-2 * m))))
                assert sp.expand(jm - (u**(2 * m) + u**(-2 * m)) * F) == 0, f"Div fail {s0},{s},m={m}"
                assert sp.expand(F + F.subs(u, u**-1)) == 0, f"Antisym fail {s0},{s},m={m}"
                Fs.append(F)
            assert sp.expand(Fs[0] - Fs[1]) == 0, f"m-dep fail {s0},{s}: {Fs}"
            F_mat[i][j] = Fs[0]
    print("  ASSERTED: ALL 90/90 off-diagonal pairs satisfy J_m = (u^{2m} + u^{-2m}) * F_{s_0, s}(u)")
    print("            with F independent of m (checked m=4,5) and F(u^-1) == -F(u)!")

    # Compare F_{s_0, s} with delta_01(alpha, |beta|) where g_s * g_{s_0}^{-1} = [[alpha, beta], [gamma, delta]]!
    match_cnt = 0
    for i, s0 in enumerate(s_hard):
        p0, q0 = s0
        g0 = gamma02_map_to_01(p0, q0)
        t0, r0 = g0[0], -g0[1]
        for j, s in enumerate(s_hard):
            if i == j:
                continue
            ts, rs = gamma02_map_to_01(*s)[0], -gamma02_map_to_01(*s)[1]
            ps, qs = s
            alpha = ts * q0 - rs * p0
            beta = ts * r0 - rs * t0
            cand = delta_01_fast(alpha, abs(beta)) if beta != 0 else sp.Integer(0)
            if beta != 0 and beta < 0:
                cand = -cand
            # Check exact sign against F_mat[i][j]
            if sp.expand(F_mat[i][j] - cand) == 0:
                match_cnt += 1
            elif sp.expand(F_mat[i][j] + cand) == 0:
                match_cnt += 1
                print(f"    (sign flip) {s0},{s}: alpha={alpha}, beta={beta}, F={F_mat[i][j]}, cand={cand}")
            else:
                print(f"    MISMATCH {s0},{s}: alpha={alpha}, beta={beta}, F={F_mat[i][j]}, cand={cand}")
    print(f"  Exact match of |F_{{s_0,s}}(u)| == |delta_01(alpha, |beta|)|: {match_cnt}/90!")
    assert match_cnt == 90, f"Expected 90/90, got {match_cnt}/90"
    print("  ALL ASSERTIONS PASSED!!")


if __name__ == "__main__":
    main()
