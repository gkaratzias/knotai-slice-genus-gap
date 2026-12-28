"""Tabulate exact Delta_{p/q}(0/1, 1; u) / Vt^2 for w = (1, -1, -1, 1)
across many coprime (p, q) with p > 0, q > 0 to read off the exact closed-form formula!
Also inspect the exact Alexander-grading function of r(p/q) at y-crossings!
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

    print("=== Delta_{p/q}(0/1, 1; u) / Vt^2 for coprime p > 0, q > 0 (p odd!) ===")
    print(f"  {'q':>2s} | results for odd p = 1, 3, 5, 7, ... (gcd(p,q)=1)")
    print("-" * 80)
    for q in range(1, 7):
        items = []
        for p in range(1, 10, 2):
            if math.gcd(p, q) != 1:
                continue
            cR = build_r_pq_fixed(p, q)
            dR, aR = check_curved_undirected(f"r({p}/{q})", *cR, w)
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
            diff = sp.expand(poly(stP, mP) - poly(stQ, mQ))
            quot = sp.expand(sp.cancel(diff / Vt**2))
            items.append(f"{p}/{q}: {quot}")
        print(f"  q={q} | " + "  ;  ".join(items))


if __name__ == "__main__":
    main()
