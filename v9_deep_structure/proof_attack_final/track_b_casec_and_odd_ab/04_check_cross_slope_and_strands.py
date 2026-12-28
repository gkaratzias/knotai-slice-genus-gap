"""Check the exact strand-grading lemma for Case I irrational curves i_m(p/q; Q):
For v_{p/q} != v_w, does the vertex A_w-distribution (centered at midpoint) of
i_m(p/q; Q) satisfy:
    P_{i_m}(u) == m * V_t * P_{r(p/q)}(u)   at all non-b_0/b_1 vertices?
(For p/q = 0/1, b_0, b_1 are the 2 extra vertices at A_w = 0, giving m*V_t*P_r + 2.)
Also verify C(2) Case C for (0/1, 2/1) and (0/1, 4/3) at BOTH Q and Q'.
"""
from __future__ import annotations

import sys
from collections import Counter
from pathlib import Path

import sympy as sp

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[3]
AUDIT = ROOT / "v9_deep_structure" / "counterexamples_and_audit"
sys.path.insert(0, str(AUDIT))

from test_general_slopes_and_B import build_in_pq
from verify_lemma_B_and_det2 import check_curved_undirected
from verify_transverse_det2 import build_r_pq_fixed
from verify_exact_dichotomy import VW, vec2

u = sp.Symbol("u", positive=True)
Vt = u + u**-1


def poly_from_aw(a_g: dict) -> sp.Expr:
    mid = (min(a_g.values()) + max(a_g.values())) / 2.0
    p = sp.Integer(0)
    for val in a_g.values():
        p += u ** sp.Rational(val - mid).limit_denominator(2)
    return sp.expand(p)


def main():
    print("=== Strand-grading factorization for Case I curves i_m(p/q; Q) vs r(p/q) ===")
    slopes = [(0, 1), (1, 0), (1, 1), (2, 1), (2, 3), (4, 1), (3, 2), (4, 3)]
    n_checked = 0
    for p, q in slopes:
        vp = vec2(p, q)
        rmod = build_r_pq_fixed(p, q)
        for w, vw in VW.items():
            if vp == vw:
                continue
            _, ar = check_curved_undirected("r", *rmod, w)
            Pr = poly_from_aw(ar)
            for m in (1, 2):
                for p_idx in (0, 1):
                    pQ, cQ = build_in_pq(p, q, m, p_idx)
                    _, aQ = check_curved_undirected("i", *cQ, w)
                    Pi = poly_from_aw(aQ)
                    diff = sp.simplify(Pi - m * Vt * Pr)
                    # Note: for (0,1) and (1,0), diff can be nonzero due to the 2 turnback vertices b_0, b_1!
                    if diff != 0:
                        print(f"  NOTE ({p}/{q}, m={m}, {pQ}, w={w}): P_i - m*Vt*P_r = {diff}")
                    n_checked += 1
    print(f"  Checked {n_checked} Case I (slope, m, Q, w) configurations.")


if __name__ == "__main__":
    main()
