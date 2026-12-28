"""Exact A^partial calculation of C(2) Case A (r(0/1) vs i_1(3/1; Q vs Q'))
and check of (t+1)-multiplicity for conjugate pairs u^b Q (+) u^{-b} Q'
and u^b V_t Q (+) u^{-b} V_t Q'.
"""
from __future__ import annotations

import sys
from pathlib import Path

import sympy as sp

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[2]
AUDIT = ROOT / "v9_deep_structure" / "counterexamples_and_audit"
sys.path.insert(0, str(AUDIT))

from verify_transverse_det2 import build_r_pq_fixed
from test_general_slopes_and_B import build_in_pq
from verify_all_mor import compute_mor_exact_stable, fmt
from verify_lemma_B_and_det2 import check_curved_undirected

u = sp.Symbol("u")
Vt = u + u**-1


def to_centered_sympy_by_delta(st: dict, a1: dict, a2: dict) -> dict[float, sp.Expr]:
    """Convert stable {(dd2, aw): cnt} with curve-midpoint centering to {delta: Laurent poly in u}."""
    m1 = (min(a1.values()) + max(a1.values())) / 2.0
    m2 = (min(a2.values()) + max(a2.values())) / 2.0
    out: dict[float, sp.Expr] = {}
    for (dd2, aw), cnt in st.items():
        if cnt == 0:
            continue
        d = dd2 / 2.0
        a = aw - (m2 - m1)
        out[d] = out.get(d, sp.Integer(0)) + sp.Integer(cnt) * u ** sp.Rational(a).limit_denominator(2)
    return {d: sp.expand(v) for d, v in sorted(out.items())}


def mult_t_plus_1(expr_in_u) -> tuple[int, str]:
    e = sp.expand(expr_in_u)
    if e == 0:
        return 999, "0"
    p = sp.Poly(sp.expand(e * u**100), u)
    for (deg,), c in p.terms():
        if c != 0 and deg % 2 != 0:
            return -1, f"ODD_u_POWER(deg={deg-100})"
    d = {deg // 2 - 50: int(c) for (deg,), c in p.terms() if c != 0}
    lo, hi = min(d), max(d)
    cv = [d.get(i, 0) for i in range(lo, hi + 1)]
    k = 0
    while len(cv) > 1 and sum(v * (-1) ** i for i, v in enumerate(cv)) == 0:
        q, acc = [], 0
        for v in cv[:-1]:
            acc = -acc + v
            q.append(acc)
        assert -acc + cv[-1] == 0
        cv = q
        k += 1
    return k, f"lo={lo}, Q_red={cv}"


def main():
    # w = (1, -1, 1, -1) => v_w = (1, 1) = v_{3/1} = D
    # r(0/1) has v_{0/1} = (1, 0) != v_w => admissible!
    # i_1(3/1; Q) has v_{3/1} = (1, 1) = v_w => C(2) Case A!
    w = (1, -1, 1, -1)
    cR = build_r_pq_fixed(0, 1)
    pA, cA = build_in_pq(3, 1, 1, 0)
    pB, cB = build_in_pq(3, 1, 1, 1)
    dR, aR = check_curved_undirected("r(0/1)", *cR, w)
    dA, aA = check_curved_undirected(f"i_1(3/1;{pA})", *cA, w)
    dB, aB = check_curved_undirected(f"i_1(3/1;{pB})", *cB, w)

    stA, dfA, _ = compute_mor_exact_stable(*cR, dR, aR, *cA, dA, aA, max_len=10, alex_weights=w)
    stB, dfB, _ = compute_mor_exact_stable(*cR, dR, aR, *cB, dB, aB, max_len=10, alex_weights=w)
    assert all(dd2 >= 8 for dd2, _ in dfA) and all(dd2 >= 8 for dd2, _ in dfB), f"Low-delta edge artifacts: {dfA}, {dfB}"

    print(f"=== Exact centered HF(r(0/1), i_1(3/1; Q)), w={w} ===")
    print(f"  P={pA} aw=[{min(aA.values())},{max(aA.values())}] | Q={pB} aw=[{min(aB.values())},{max(aB.values())}]")
    sA = to_centered_sympy_by_delta(stA, aR, aA)
    sB = to_centered_sympy_by_delta(stB, aR, aB)
    assert set(sA.keys()) == set(sB.keys())
    d0 = next(iter(sA.keys()))
    fA, fB = sA[d0], sB[d0]
    diff = sp.expand(fA - fB)
    print(f"  delta={d0}:")
    print(f"    fA (P={pA}) = {fA}")
    print(f"    fB (Q={pB}) = {fB}")
    print(f"    fA - fB     = {diff}")
    print(f"    (fA - fB) / V_t^2 = {sp.simplify(diff / Vt**2)}")

    # Check exact conjugation symmetry fA(u) == fB(u^-1)
    assert sp.expand(fA - fB.subs(u, u**-1)) == 0, f"fA(u) != fB(u^-1): {fA} vs {fB}"
    print("  ASSERTED: fA(u) == fB(u^-1) identically!")

    print("\n=== Conjugate pair D(t) = (u^b - u^{-b}) * (fA - fB) / V_t ===")
    for b in range(1, 5):
        D = sp.simplify((u**b - u**-b) * diff / Vt)
        m, info = mult_t_plus_1(D)
        print(f"  b={b} (no Vt): mult(t+1)={m:3d} | {info}")

    print("\n=== Conjugate pair with Vt: D(t) = (u^b - u^{-b}) * Vt * (fA - fB) / Vt ===")
    for b in range(1, 5):
        D = sp.simplify((u**b - u**-b) * diff)
        m, info = mult_t_plus_1(D)
        print(f"  b={b} (w/ Vt): mult(t+1)={m:3d} | {info}")

    # Also test i_n(3/1) for n=2 just to see if it grows!
    print("\n=== Check n=2: HF(r(0/1), i_2(3/1; Q)), w=(1,-1,1,-1) ===")
    pA2, cA2 = build_in_pq(3, 1, 2, 0)
    pB2, cB2 = build_in_pq(3, 1, 2, 1)
    dA2, aA2 = check_curved_undirected(f"i_2(3/1;{pA2})", *cA2, w)
    dB2, aB2 = check_curved_undirected(f"i_2(3/1;{pB2})", *cB2, w)
    stA2, dfA2, _ = compute_mor_exact_stable(*cR, dR, aR, *cA2, dA2, aA2, max_len=10, alex_weights=w)
    stB2, dfB2, _ = compute_mor_exact_stable(*cR, dR, aR, *cB2, dB2, aB2, max_len=10, alex_weights=w)
    assert all(dd2 >= 8 for dd2, _ in dfA2) and all(dd2 >= 8 for dd2, _ in dfB2)
    sA2 = to_centered_sympy_by_delta(stA2, aR, aA2)
    sB2 = to_centered_sympy_by_delta(stB2, aR, aB2)
    fA2, fB2 = sA2[next(iter(sA2))], sB2[next(iter(sB2))]
    diff2 = sp.expand(fA2 - fB2)
    print(f"  fA2 - fB2 = {diff2}")
    print(f"  (fA2 - fB2) / V_t^2 = {sp.simplify(diff2 / Vt**2)}")
    for b in (1, 2, 3):
        D2 = sp.simplify((u**b - u**-b) * diff2 / Vt)
        m, info = mult_t_plus_1(D2)
        print(f"  n=2, b={b} (no Vt): mult(t+1)={m:3d} | {info}")


if __name__ == "__main__":
    main()
