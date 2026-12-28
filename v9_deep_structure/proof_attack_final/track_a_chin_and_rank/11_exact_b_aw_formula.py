"""Verify the EXACT closed-form formula relating:
    Delta_{p/q}(0/1, 1; u) / Vt^2
to the centered Alexander weights A(x) of the generators x of r(p/q) at idempotent b (y=0)
and d (y=1)!

WAIT: By definition, in Mor(r(p/q), b_1), the b-idempotent generators of r(p/q) pair with
the b_0, b_top generators of b_1 (and the d-idempotent generators pair with d_0, d_top of d_1)!
Let's check directly:
    B(u) = sum_{e(x) = b} u^{A(x)}
    D(u) = sum_{e(x) = d} u^{A(x)}
and compare (B(u) - D(u)) / (u - u^-1) or (B(u) - B(u^-1)) with Delta_{p/q}(0/1, 1; u) / Vt^2!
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


def main():
    w = (1, -1, -1, 1)
    _, cP = build_in_pq(0, 1, 1, 0)
    _, cQ = build_in_pq(0, 1, 1, 1)
    dP, aP = check_curved_undirected("P", *cP, w)
    dQ, aQ = check_curved_undirected("Q", *cQ, w)

    print("=== Exact formula test: Delta_{p/q}(0/1, 1; u) / Vt^2 vs b/d Alexander weights of r(p/q) ===")
    for p, q in [
        (1, 1), (1, 2), (1, 3), (1, 4), (3, 4), (1, 5), (3, 5),
        (1, 6), (5, 6), (1, 7), (3, 7), (5, 7), (1, 8), (3, 8), (5, 8), (7, 8),
        (3, 1), (3, 2), (5, 2), (5, 3), (7, 4), (7, 5),
    ]:
        cR = build_r_pq_fixed(p, q)
        dR, aR = check_curved_undirected("R", *cR, w)
        stP, dfP, _ = compute_mor_exact_stable(*cR, dR, aR, *cP, dP, aP, max_len=10, alex_weights=w)
        stQ, dfQ, _ = compute_mor_exact_stable(*cR, dR, aR, *cQ, dQ, aQ, max_len=10, alex_weights=w)
        assert all(dd2 >= 8 for dd2, _ in dfP) and all(dd2 >= 8 for dd2, _ in dfQ)
        mR = (min(aR.values()) + max(aR.values())) / 2.0
        mP = (min(aP.values()) + max(aP.values())) / 2.0
        mQ = (min(aQ.values()) + max(aQ.values())) / 2.0
        def poly(st, m2):
            return sp.expand(sum(cnt * u ** sp.Rational(aw - (m2 - mR)).limit_denominator(2) for (dd2, aw), cnt in st.items()))
        fP, fQ = poly(stP, mP), poly(stQ, mQ)
        delta_q = sp.expand(sp.cancel((fP - fQ) / Vt**2))

        # Now compute B(u) = sum_{e(x)=b} u^{A(x)} and D(u) = sum_{e(x)=d} u^{A(x)}
        B = sp.expand(sum(u ** sp.Rational(aR[i] - mR).limit_denominator(2) for i, idm in enumerate(cR[0]) if idm == 1))
        D = sp.expand(sum(u ** sp.Rational(aR[i] - mR).limit_denominator(2) for i, idm in enumerate(cR[0]) if idm == 3))
        # Also try signed sum! Check B(u) - B(u^-1) vs delta_q, and check (B(u) - D(u)) vs (fP - fQ)
        cand1 = sp.expand(B - B.subs(u, u**-1))
        cand2 = sp.expand(B - D)
        # Check exact ratio between fP and (B + D) or B!
        err_cand2 = sp.expand(delta_q - cand2)
        err_fP_B = sp.expand(sp.cancel(fP / Vt**2) - B)
        # Print only if mismatch, otherwise assert!
        if err_fP_B == 0:
            print(f"  EXACT fP/Vt^2 == B(u) for {p}/{q}: B={B}")
        else:
            # Check fP / Vt vs B!
            fP_div_Vt = sp.expand(sp.cancel(fP / Vt))
            print(f"  {p}/{q}: delta_q={delta_q} | B={B} | D={D} | B-D={cand2} | fP/Vt={fP_div_Vt}")


if __name__ == "__main__":
    main()
