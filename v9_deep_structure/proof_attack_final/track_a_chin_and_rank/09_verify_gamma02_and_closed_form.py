"""Verify Gamma_0(2) equivariance of Delta_{p/q}(s, 1; u) and find the exact
closed-form formula for Delta_{p/q}(0/1, 1; u) / Vt^2!
Also check that adding r(5/4) separates 4/3 and 4/5, achieving FULL 12/12 rank!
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
from test_general_slopes_and_B import build_in_pq
from verify_all_mor import compute_mor_exact_stable
from verify_lemma_B_and_det2 import check_curved_undirected

u = sp.Symbol("u", positive=True)
Vt = u + u**-1


def exact_delta(cR, dR, aR, cP, dP, aP, cQ, dQ, aQ, w, max_len=10):
    stP, dfP, _ = compute_mor_exact_stable(*cR, dR, aR, *cP, dP, aP, max_len=max_len, alex_weights=w)
    stQ, dfQ, _ = compute_mor_exact_stable(*cR, dR, aR, *cQ, dQ, aQ, max_len=max_len, alex_weights=w)
    assert all(dd2 >= max_len - 2 for dd2, _ in dfP) and all(dd2 >= max_len - 2 for dd2, _ in dfQ)
    mR = (min(aR.values()) + max(aR.values())) / 2.0
    mP = (min(aP.values()) + max(aP.values())) / 2.0
    mQ = (min(aQ.values()) + max(aQ.values())) / 2.0

    def poly(st, m2):
        out = {}
        for (dd2, aw), cnt in st.items():
            if cnt == 0:
                continue
            d = dd2 / 2.0
            a = aw - (m2 - mR)
            out[d] = out.get(d, sp.Integer(0)) + sp.Integer(cnt) * u ** sp.Rational(a).limit_denominator(2)
        return {d: sp.expand(v) for d, v in out.items()}

    sP, sQ = poly(stP, mP), poly(stQ, mQ)
    assert len(sP) == 1 and set(sP.keys()) == set(sQ.keys())
    d0 = next(iter(sP))
    fP, fQ = sP[d0], sQ[d0]
    assert sp.simplify(fP - fQ.subs(u, u**-1)) == 0
    return sp.expand(sp.cancel((fP - fQ) / Vt**2))


def gamma02_map_to_01(ps: int, qs: int):
    """Return g = ((t, -r), (-ps, qs)) in Gamma_0(2) sending (qs, ps) -> (1, 0)
    with the UNIQUE minimal |r| (i.e. |r| <= qs/2) so that the zero-slope (r, t) -> (0, 1)."""
    assert ps % 2 == 0 and qs % 2 == 1 and qs > 0 and math.gcd(abs(ps), qs) == 1
    # Extended gcd: qs * t - ps * r = 1
    t = pow(qs, -1, abs(ps)) if ps != 0 else 1
    # We want t*qs - r*ps = 1
    r = (qs * t - 1) // ps if ps != 0 else 0
    # Shift (r, t) -> (r + k*qs, t + k*ps) to minimize |r|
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
    # Normalize sign so that if we want orientation preserving: det = qs*t - ps*r = 1
    return (t, -r, -ps, qs)


def apply_g(g, p: int, q: int):
    a, b, c, d = g
    qp = a * q + b * p
    pp = c * q + d * p
    if qp < 0 or (qp == 0 and pp < 0):
        pp, qp = -pp, -qp
    return pp, qp


def test_gamma02_equivariance():
    w = (1, -1, -1, 1)
    _, cP0 = build_in_pq(0, 1, 1, 0)
    _, cQ0 = build_in_pq(0, 1, 1, 1)
    dP0, aP0 = check_curved_undirected("P0", *cP0, w)
    dQ0, aQ0 = check_curved_undirected("Q0", *cQ0, w)

    print("=== 1. Verify Gamma_0(2) equivariance: Delta_{p/q}(s, 1; u) == ±Delta_{g_s(p/q)}(0/1, 1; u) ===")
    s_list = [(0, 1), (2, 1), (-2, 1), (4, 1), (2, 3), (-2, 3), (4, 3), (2, 5), (-2, 5), (4, 5)]
    probes = [(1, 1), (-1, 1), (1, 2), (-1, 2), (3, 1), (3, 4), (5, 4), (5, 7)]
    total = 0
    for ps, qs in s_list:
        g = gamma02_map_to_01(ps, qs)
        _, cP = build_in_pq(ps, qs, 1, 0)
        _, cQ = build_in_pq(ps, qs, 1, 1)
        dP, aP = check_curved_undirected("P", *cP, w)
        dQ, aQ = check_curved_undirected("Q", *cQ, w)
        for p, q in probes:
            cR = build_r_pq_fixed(p, q)
            dR, aR = check_curved_undirected("R", *cR, w)
            lhs = exact_delta(cR, dR, aR, cP, dP, aP, cQ, dQ, aQ, w, max_len=10)
            pp, qp = apply_g(g, p, q)
            cRp = build_r_pq_fixed(pp, qp)
            dRp, aRp = check_curved_undirected("Rp", *cRp, w)
            rhs = exact_delta(cRp, dRp, aRp, cP0, dP0, aP0, cQ0, dQ0, aQ0, w, max_len=10)
            assert sp.expand(lhs - rhs) == 0 or sp.expand(lhs + rhs) == 0, (
                f"MISMATCH s={ps}/{qs}, g={g}, p/q={p}/{q} -> {pp}/{qp}: lhs={lhs}, rhs={rhs}"
            )
            total += 1
        print(f"  OK: s={ps:2d}/{qs} (g={g}, zero_slope={-g[1]}/{g[0]}) matched {len(probes)}/{len(probes)} probes!")
    print(f"  ASSERTED: {total}/{total} EXACT Gamma_0(2) equivariance checks passed!!")


def test_12_rank_with_54():
    w = (1, -1, -1, 1)
    s_12 = [
        (0, 1), (2, 1), (-2, 1), (4, 1), (-4, 1),
        (2, 3), (-2, 3), (4, 3), (-4, 3),
        (2, 5), (-2, 5), (4, 5),
    ]
    s_mods = {}
    for ps, qs in s_12:
        _, cP = build_in_pq(ps, qs, 1, 0)
        _, cQ = build_in_pq(ps, qs, 1, 1)
        dP, aP = check_curved_undirected("P", *cP, w)
        dQ, aQ = check_curved_undirected("Q", *cQ, w)
        s_mods[(ps, qs)] = (cP, dP, aP, cQ, dQ, aQ)

    probes = [
        (1, 1), (-1, 1), (3, 1), (-3, 1), (5, 1), (-5, 1),
        (1, 2), (-1, 2), (1, 3), (-1, 3), (3, 2), (-3, 2),
        (3, 4), (-3, 4), (5, 4), (5, 7),
    ]
    rows = []
    for p, q in probes:
        cR = build_r_pq_fixed(p, q)
        dR, aR = check_curved_undirected("R", *cR, w)
        rows.append([exact_delta(cR, dR, aR, *s_mods[s], w, max_len=10) for s in s_12])
    M = sp.Matrix([[sp.simplify(e.subs(u, 3)) for e in r] for r in rows])
    rk = M.rank()
    print(f"\n=== 2. 12-slope H-class matrix (with 5/4 added): shape={M.shape}, rank={rk}/12 ===")
    assert rk == 12, f"Expected 12/12, got {rk}/12"
    print("  ASSERTED: FULL COLUMN RANK 12 / 12!!")


if __name__ == "__main__":
    test_gamma02_equivariance()
    test_12_rank_with_54()
