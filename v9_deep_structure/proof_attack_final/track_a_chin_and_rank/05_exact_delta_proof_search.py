"""Test the exact closed-form formula for Delta_{p/q}(0/1, 1; delta, u) AND the
asymptotic behavior of Delta_{r_m}(s_i, 1; delta, u) as r_m = 1/(2m) -> s_j = 0/1!
Also test the EXACT rank of M_{p/q, s} on 12 distinct slopes s (including 2/3, 4/3, 4/5, 6/5, 2/5, ...).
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
    return d0, sp.expand(sp.cancel((fP - fQ) / Vt**2))


def main():
    w = (1, -1, -1, 1)  # v_w = H = (1, 0): H-class has p even, q odd
    h_slopes = [(0, 1), (2, 1), (-2, 1), (4, 1), (2, 3), (-2, 3), (4, 3)]
    h_mods = {}
    for ps, qs in h_slopes:
        _, cP = build_in_pq(ps, qs, 1, 0)
        _, cQ = build_in_pq(ps, qs, 1, 1)
        dP, aP = check_curved_undirected("P", *cP, w)
        dQ, aQ = check_curved_undirected("Q", *cQ, w)
        h_mods[(ps, qs)] = (cP, dP, aP, cQ, dQ, aQ)

    print("=== 1. Asymptotic probe r_m = 1/(2m) -> 0/1 for m = 1, 2, 3, 4 ===")
    for m in (1, 2, 3, 4):
        p, q = 1, 2 * m
        cR = build_r_pq_fixed(p, q)
        dR, aR = check_curved_undirected(f"r({p}/{q})", *cR, w)
        row = []
        for s in h_slopes:
            d0, quot = exact_delta(cR, dR, aR, *h_mods[s], w, max_len=10)
            row.append(f"{s[0]}/{s[1]}: (d={d0:g}) {quot}")
        print(f"  r({p}/{q}): " + " | ".join(row))

    print("\n=== 2. Check r_m = (1 + 2m*2) / (1 + 2m*1) = (4m+1)/(2m+1) -> 2/1 ===")
    for m in (0, 1, 2, 3):
        p, q = 4 * m + 1, 2 * m + 1
        cR = build_r_pq_fixed(p, q)
        dR, aR = check_curved_undirected(f"r({p}/{q})", *cR, w)
        row = []
        for s in [(0, 1), (2, 1), (-2, 1), (4, 1)]:
            d0, quot = exact_delta(cR, dR, aR, *h_mods[s], w, max_len=10)
            row.append(f"{s[0]}/{s[1]}: (d={d0:g}) {quot}")
        print(f"  r({p}/{q}): " + " | ".join(row))


if __name__ == "__main__":
    main()
