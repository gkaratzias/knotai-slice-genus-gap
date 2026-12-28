"""Compute exact Delta_{p/q}(0/1, 1; u) / Vt^2 for q = 1..9 and compare with
the exact signed-step / Chebyshev / lattice-walk formula!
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


def delta_01(p, q, cP, dP, aP, cQ, dQ, aQ, w):
    cR = build_r_pq_fixed(p, q)
    dR, aR = check_curved_undirected("R", *cR, w)
    stP, dfP, _ = compute_mor_exact_stable(*cR, dR, aR, *cP, dP, aP, max_len=10, alex_weights=w)
    stQ, dfQ, _ = compute_mor_exact_stable(*cR, dR, aR, *cQ, dQ, aQ, max_len=10, alex_weights=w)
    assert all(dd2 >= 8 for dd2, _ in dfP) and all(dd2 >= 8 for dd2, _ in dfQ)
    mR = (min(aR.values()) + max(aR.values())) / 2.0
    mP = (min(aP.values()) + max(aP.values())) / 2.0
    mQ = (min(aQ.values()) + max(aQ.values())) / 2.0
    def poly(st, m2):
        s = sp.Integer(0)
        for (dd2, aw), cnt in st.items():
            s += cnt * u ** sp.Rational(aw - (m2 - mR)).limit_denominator(2)
        return sp.expand(s)
    return sp.expand(sp.cancel((poly(stP, mP) - poly(stQ, mQ)) / Vt**2))


def main():
    w = (1, -1, -1, 1)
    _, cP = build_in_pq(0, 1, 1, 0)
    _, cQ = build_in_pq(0, 1, 1, 1)
    dP, aP = check_curved_undirected("P", *cP, w)
    dQ, aQ = check_curved_undirected("Q", *cQ, w)

    # Also test candidate closed-form formula:
    # In r(p/q), the line crosses y=k at x_k = k*q/p (k = 0..p-1).
    # Count integer points strictly between consecutive crossings?
    # Let run_lengths(p, q) = [floor((k+1)*q/p) - floor(k*q/p) for k in range(p)]!
    # Wait: test sum_{k=0}^{p-1} (u^{r_k} - u^{-r_k})!
    def candidate(p: int, q: int):
        # For r = p/q with p odd > 0, q > 0, gcd(p,q)=1
        # Wait: for q=5, p=3: floor(5/3)=1, floor(10/3)=3, floor(15/3)=5 -> diffs [1, 2, 2] -> u + 2u^2? NO, we got u^3 + 2u!
        # Check centered difference of the piecewise-linear walk of a_k!
        # In r(p/q), list crossings x in [0, q) with sign (-1)^floor(y)!
        # Let S_j = floor(j*q/p) for j=0..p (total q), then check exact aw!
        return None

    print("=== Exact Delta_{p/q}(0/1, 1; u) / Vt^2 for q = 4..9, 0 < p < q (p odd) ===")
    for q in range(4, 10):
        print(f"\n  q = {q}:")
        for p in range(1, q, 2):
            if math.gcd(p, q) != 1:
                continue
            val = delta_01(p, q, cP, dP, aP, cQ, dQ, aQ, w)
            # Extract positive terms (coeff, deg)
            poly_u = sp.Poly(sp.expand(val * u**20), u)
            pos = sorted([(d - 20, int(c)) for (d,), c in poly_u.terms() if d > 20], reverse=True)
            # Also check exact candidate:
            # Partition of q from positive terms:
            # Also check the exact aw of the p 'y'-crossings (b and d) on r(p/q)!
            cR = build_r_pq_fixed(p, q)
            dR, aR = check_curved_undirected("R", *cR, w)
            midR = (min(aR.values()) + max(aR.values())) / 2.0
            # At y-crossings (idems 1='b', 3='d'):
            b_aw = sorted([aR[i] - midR for i, idm in enumerate(cR[0]) if idm in (1, 3)])
            # Print positive terms of Delta/Vt^2 alongside aw at 'b' and 'd'
            print(f"    {p}/{q}: pos_terms={pos}  |  |b_aw|={sorted({abs(x) for x in b_aw})}")


if __name__ == "__main__":
    main()
