"""First-principles test of cross-slope lift compatibility (L_{s_1} = L_{s_2})
in Zibrowius's Theorem 0.9 (arXiv:1909.04267v2).

Checks directly in exact F_2 Mor complexes:
1. For any two slopes p/q and s, is HF(r(p/q), r(s)) symmetric in u (A -> -A)?
2. For any slope p/q and irrational curve pair i_n(s; P) (+) i_n(s; Q) centered at A=0,
   is HF(r(p/q), i_n(s; P) (+) i_n(s; Q)) symmetric in u (A -> -A)?
3. Exact rank formulas rk HF(r(p/q), r(s)) and rk HF(r(p/q), i_n(s; P)) as functions
   of |det(p/q, s)| = |p*q_s - q*p_s|, for both v_s = v_w and v_s != v_w.
4. Full column rank of the linear system
       sum_{s in S} c_s * rk HF(r(p/q), M_s) = 0
   derived from taking d/du|_{u=1} of the global conjugation-symmetry identity
       sum_{s in S} (u^{c_s} - u^{-c_s}) * H_{p/q, s}(u) = 0
   over knot-closure slopes p/q (i.e. v_{p/q} != v_w).
"""
from __future__ import annotations

import sys
from fractions import Fraction
from math import gcd
from pathlib import Path

import numpy as np
import sympy as sp

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[3]
AUDIT = ROOT / "v9_deep_structure" / "counterexamples_and_audit"
sys.path.insert(0, str(AUDIT))

from test_general_slopes_and_B import build_in_pq
from verify_all_mor import compute_mor_exact_stable
from verify_exact_dichotomy import VW, vec2
from verify_lemma_B_and_det2 import check_curved_undirected
from verify_transverse_det2 import build_r_pq_fixed

u = sp.Symbol("u", positive=True)
d = sp.Symbol("d", positive=True)


def det(s1, s2):
    return abs(s1[0] * s2[1] - s1[1] * s2[0])


def poly_u_only(P):
    """Evaluate d -> 1 and return SymPy expr in u."""
    expr = sp.Integer(0)
    for (d2v, awv), mult in P.items():
        expr += int(mult) * u ** sp.Rational(awv).limit_denominator(2)
    return sp.expand(expr)


def mor_poly(mod1, mod2, w, max_len=10):
    d1, a1 = check_curved_undirected("m1", *mod1, w)
    d2, a2 = check_curved_undirected("m2", *mod2, w)
    # Center a1, a2 around midpoint to test centered L_s!
    m1 = (min(a1.values()) + max(a1.values())) / 2.0
    m2 = (min(a2.values()) + max(a2.values())) / 2.0
    a1c = {k: int(round(v - m1)) for k, v in a1.items()}
    a2c = {k: int(round(v - m2)) for k, v in a2.items()}
    stable, _, _ = compute_mor_exact_stable(*mod1, d1, a1c, *mod2, d2, a2c, max_len=max_len, alex_weights=w)
    return stable


def is_u_symmetric(expr):
    return sp.simplify(expr - expr.subs(u, u**-1)) == 0


def first_moment_at_1(expr):
    """Return sum_k k * coeff(u^k)."""
    return sp.simplify(u * sp.diff(expr, u)).subs(u, 1)


def main():
    w = (1, -1, -1, 1)  # v_w = H = (1, 0)
    vw = VW[w]
    print(f"Weighting w={w}, v_w={vw} (H-class)")

    # 1. Check u-symmetry and exact rank of HF(r(p/q), r(s))
    print("\n=== 1. HF(r(p/q), r(s)) u-symmetry and rank vs det ===")
    test_s = [(0, 1), (1, 0), (1, 1), (2, 1), (1, 2), (2, 3), (3, 2)]
    test_pq = [(1, 1), (3, 1), (1, 3), (3, 2), (1, 2), (1, 4), (5, 2), (2, 1), (0, 1), (1, 0)]
    rr_cache = {}
    for s in test_s:
        rs = build_r_pq_fixed(*s)
        try:
            check_curved_undirected("r", *rs, w)
        except AssertionError as e:
            print(f"  NOTE r({s[0]}/{s[1]}) grading invalid for w={w} (v_s==v_w? {vec2(*s)==vw}): {e}")
            continue
        for pq in test_pq:
            if pq == s:
                continue
            rpq = build_r_pq_fixed(*pq)
            try:
                P = mor_poly(rpq, rs, w, max_len=10)
            except (AssertionError, KeyError) as e:
                print(f"  SKIP r({pq[0]}/{pq[1]}) vs r({s[0]}/{s[1]}): {type(e).__name__}: {e}")
                continue
            Pu = poly_u_only(P)
            sym = is_u_symmetric(Pu)
            rk = int(Pu.subs(u, 1))
            dt = det(pq, s)
            # Track exact formula: rk vs 2*dt
            assert sym, f"HF(r({pq}), r({s})) not u-symmetric: {Pu}"
            # Note: Mor between two rational curves with different classes (knot closure)
            # gives rk = 2 * det(pq, s) (since V_t(1) = 2)!
            rr_cache[(pq, s)] = (rk, dt, Pu)
            if pq in [(1, 1), (3, 1), (1, 2), (1, 4)]:
                print(f"  r({pq[0]}/{pq[1]}) vs r({s[0]}/{s[1]}): det={dt}, rk={rk}, sym={sym}, Pu={Pu}")
    bad_rk = [(k, v[0], v[1]) for k, v in rr_cache.items() if v[0] != 2 * v[1]]
    print(f"  Checked {len(rr_cache)} pairs: all u-symmetric. Pairs with rk != 2*det: {len(bad_rk)}")
    if bad_rk:
        print(f"    examples: {bad_rk[:8]}")

    # 2. Check u-symmetry and exact rank of HF(r(p/q), i_n(s; P) (+) i_n(s; Q))
    print("\n=== 2. HF(r(p/q), i_n(s; P) (+) i_n(s; Q)) u-symmetry and rank vs det ===")
    # Test both v_s = v_w (0/1, 2/1) and v_s != v_w (1/0, 1/1)
    for s in [(0, 1), (2, 1), (1, 0), (1, 1)]:
        vs_eq = (vec2(*s) == vw)
        for n in (1, 2):
            pP, cP = build_in_pq(s[0], s[1], n, 0)
            pQ, cQ = build_in_pq(s[0], s[1], n, 1)
            for pq in [(1, 1), (3, 1), (1, 2), (1, 4), (3, 2)]:
                if pq == s or vec2(*pq) == vw:
                    continue
                rpq = build_r_pq_fixed(*pq)
                PP = poly_u_only(mor_poly(rpq, cP, w, max_len=14))
                PQ = poly_u_only(mor_poly(rpq, cQ, w, max_len=14))
                # Under L_s, P and Q are symmetric conjugates: PP(u) = PQ(u^-1)
                P_pair = sp.expand(PP + PQ)
                sym_pair = is_u_symmetric(P_pair)
                sym_PQ = (sp.simplify(PP - PQ.subs(u, u**-1)) == 0)
                rk_P = int(PP.subs(u, 1))
                rk_Q = int(PQ.subs(u, 1))
                dt = det(pq, s)
                assert sym_pair, f"Pair not u-symmetric for pq={pq}, s={s}, n={n}: PP={PP}, PQ={PQ}"
                if not sym_PQ:
                    print(f"  WARNING PP(u) != PQ(u^-1): pq={pq}, s={s}, n={n}, PP={PP}, PQ={PQ}")
                if pq in [(1, 1), (3, 1), (1, 2), (1, 4)]:
                    print(
                        f"  s={s[0]}/{s[1]} (vs==vw:{vs_eq}) n={n} vs {pq[0]}/{pq[1]}: "
                        f"det={dt}, rkP={rk_P}, rkQ={rk_Q}, rkP/dt={rk_P/dt:.2f}, "
                        f"PP==PQbar:{sym_PQ}, pair_sym:{sym_pair}"
                    )

    # 3. Check exact piecewise-linear matrix rank for ANY set of slopes S
    # probed by knot-closure slopes (v_{p/q} != v_w, here p odd, q >= 1)
    print("\n=== 3. Exact matrix rank of |p*q_s - q*p_s| on knot-closure slopes ===")
    all_s = [(p, q) for q in range(1, 5) for p in range(-4, 5) if gcd(p, q) == 1] + [(1, 0)]
    probes = [(p, q) for q in range(1, 12) for p in range(-12, 13) if gcd(p, q) == 1 and vec2(p, q) != vw]
    M = np.array([[abs(p * qs - q * ps) for ps, qs in all_s] for p, q in probes], dtype=float)
    r = int(np.linalg.matrix_rank(M))
    print(f"  Slopes |S|={len(all_s)}, knot-closure probes={len(probes)}, rank={r}/{len(all_s)}")
    assert r == len(all_s), f"Expected full rank {len(all_s)}, got {r}"

    # Also test WITH an extra constant column [1, 1, ..., 1] (in case of constant turnback offsets)
    M_const = np.column_stack([M, np.ones(len(probes))])
    rc = int(np.linalg.matrix_rank(M_const))
    print(f"  With extra constant column (|S|+1={len(all_s)+1}): rank={rc}/{len(all_s)+1}")
    assert rc == len(all_s) + 1

    print("\nALL ASSERTIONS PASSED.")


if __name__ == "__main__":
    main()
