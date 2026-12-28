"""Derive and verify the EXACT closed-form formula for:
    Delta_{p/q}(s, 1; delta, u) = HF(r(p/q), i_1(s; P)) - HF(r(p/q), i_1(s; P'))
for s = 0/1 (w = (1,-1,-1,1)), s = 1/1 (w = (1,-1,1,-1)), and s = 3/1 (w = (1,-1,1,-1)).
Also check independence of the irrational offset used in build_r_pq_fixed!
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


def exact_pair_dict(c1, d1, a1, c2, d2, a2, w, max_len=10):
    st, df, _ = compute_mor_exact_stable(*c1, d1, a1, *c2, d2, a2, max_len=max_len, alex_weights=w)
    assert all(dd2 >= max_len - 2 for dd2, _ in df), f"low-delta df={df}"
    m1 = (min(a1.values()) + max(a1.values())) / 2.0
    m2 = (min(a2.values()) + max(a2.values())) / 2.0
    out = {}
    for (dd2, aw), cnt in st.items():
        if cnt == 0:
            continue
        d = dd2 / 2.0
        a = aw - (m2 - m1)
        out[d] = out.get(d, sp.Integer(0)) + sp.Integer(cnt) * u ** sp.Rational(a).limit_denominator(2)
    return {d: sp.expand(v) for d, v in out.items()}


def test_slope_family(name, w, ps, qs, probes):
    print(f"\n=== {name}: s = {ps}/{qs}, w = {w} ===")
    _, cP = build_in_pq(ps, qs, 1, 0)
    _, cQ = build_in_pq(ps, qs, 1, 1)
    dP, aP = check_curved_undirected("P", *cP, w)
    dQ, aQ = check_curved_undirected("Q", *cQ, w)
    print(f"  {'p/q':>6s} | {'det':>3s} | {'signed_det':>10s} | {'d0':>4s} | {'(fP - fQ) / Vt^2':>32s}")
    print("-" * 68)
    for p, q in probes:
        cR = build_r_pq_fixed(p, q)
        dR, aR = check_curved_undirected(f"r({p}/{q})", *cR, w)
        fP = exact_pair_dict(cR, dR, aR, cP, dP, aP, w, max_len=10)
        fQ = exact_pair_dict(cR, dR, aR, cQ, dQ, aQ, w, max_len=10)
        assert len(fP) == 1 and set(fP.keys()) == set(fQ.keys())
        d0 = next(iter(fP))
        p_e, q_e = fP[d0], fQ[d0]
        assert sp.simplify(p_e - q_e.subs(u, u**-1)) == 0
        sdet = p * qs - q * ps
        quot = sp.expand(sp.simplify((p_e - q_e) / Vt**2))
        print(f"  {f'{p}/{q}':>6s} | {abs(sdet):3d} | {sdet:10d} | {d0:4g} | {str(quot):>32s}")


def main():
    # 1. s = 0/1, w = (1, -1, -1, 1) (v_w = H)
    probes_01 = [
        (1, 0), (1, 1), (-1, 1), (1, 2), (-1, 2), (1, 3), (-1, 3), (1, 4), (-1, 4),
        (3, 1), (-3, 1), (3, 2), (-3, 2), (3, 4), (-3, 4), (5, 2), (5, 3), (7, 2),
    ]
    test_slope_family("H-class s=0/1", (1, -1, -1, 1), 0, 1, probes_01)

    # 2. s = 2/1, w = (1, -1, -1, 1) (v_w = H)
    probes_21 = [
        (1, 0), (1, 1), (-1, 1), (1, 2), (-1, 2), (3, 1), (-3, 1), (3, 2), (-3, 2),
        (5, 2), (5, 3), (1, 3), (-1, 3), (7, 3),
    ]
    test_slope_family("H-class s=2/1", (1, -1, -1, 1), 2, 1, probes_21)

    # 3. s = 1/1, w = (1, -1, 1, -1) (v_w = D)
    probes_11 = [
        (0, 1), (1, 0), (2, 1), (-2, 1), (4, 1), (-4, 1), (1, 2), (-1, 2),
        (2, 3), (-2, 3), (3, 2), (-3, 2), (4, 3), (1, 4),
    ]
    test_slope_family("D-class s=1/1", (1, -1, 1, -1), 1, 1, probes_11)

    # 4. s = 3/1, w = (1, -1, 1, -1) (v_w = D)
    test_slope_family("D-class s=3/1", (1, -1, 1, -1), 3, 1, probes_11)


if __name__ == "__main__":
    main()
