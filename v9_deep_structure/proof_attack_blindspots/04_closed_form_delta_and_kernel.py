"""Find the EXACT closed-form formula for:
    Delta_{p/q}(s, n; u) = HF(r(p/q), i_n(s; P)) - HF(r(p/q), i_n(s; P'))
for w = (1, -1, 1, -1) (v_w = D = (1,1)), s in D-class, p/q in H or V-class.

Also test the nullspace (kernel) of the linear map:
    {g_{s,n}(u)}  |-->  sum_{s,n} g_{s,n}(u) * Delta_{p/q}(s, n; u)
over a larger set of rational probe slopes p/q!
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
from verify_all_mor import compute_mor_exact_stable
from verify_lemma_B_and_det2 import check_curved_undirected

u = sp.Symbol("u", positive=True)
Vt = u + u**-1


def exact_pair_poly(cR, dR, aR, cP, dP, aP, w, max_len=10):
    stP, dfP, _ = compute_mor_exact_stable(*cR, dR, aR, *cP, dP, aP, max_len=max_len, alex_weights=w)
    assert all(dd2 >= max_len - 2 for dd2, _ in dfP), f"dfP={dfP}"
    mR = (min(aR.values()) + max(aR.values())) / 2.0
    mP = (min(aP.values()) + max(aP.values())) / 2.0
    out = {}
    for (dd2, aw), cnt in stP.items():
        if cnt == 0:
            continue
        d = dd2 / 2.0
        a = aw - (mP - mR)
        out[d] = out.get(d, sp.Integer(0)) + sp.Integer(cnt) * u ** sp.Rational(a).limit_denominator(2)
    assert len(out) == 1, f"Expected single delta, got {out}"
    d0 = next(iter(out))
    return d0, sp.expand(out[d0])


def main():
    w = (1, -1, 1, -1)  # v_w = (1, 1) = D

    # 1. Cleanly verify fP(u) == fQ(u^-1) and exact (u - u^-1) factorization for s = 1/1, n = 1..3
    print("=== 1. Exact HF(r(0/1), i_n(1/1; P)) for n = 1, 2, 3 (det = 1) ===")
    cR0 = build_r_pq_fixed(0, 1)
    dR0, aR0 = check_curved_undirected("r(0/1)", *cR0, w)
    for n in (1, 2, 3):
        pP, cP = build_in_pq(1, 1, n, 0)
        pQ, cQ = build_in_pq(1, 1, n, 1)
        dP, aP = check_curved_undirected(f"i_{n}(1/1;P)", *cP, w)
        dQ, aQ = check_curved_undirected(f"i_{n}(1/1;Q)", *cQ, w)
        d0, fP = exact_pair_poly(cR0, dR0, aR0, cP, dP, aP, w)
        d1, fQ = exact_pair_poly(cR0, dR0, aR0, cQ, dQ, aQ, w)
        assert d0 == d1
        assert sp.simplify(fP - fQ.subs(u, u**-1)) == 0
        # Factor by Vt^2
        qP = sp.simplify(fP / Vt**2)
        qQ = sp.simplify(fQ / Vt**2)
        print(f"  n={n}: fP/Vt^2 = {sp.expand(qP)}  |  fQ/Vt^2 = {sp.expand(qQ)}  |  diff/Vt^2 = {sp.expand(qP - qQ)}")

    # 2. Check FULL rank of Delta_{p/q}(s, n; u) for s = 1/1, n = 1,2,3 and s = 3/1, n = 1 and s = 1/3, n = 1
    #    using BOTH H-class and V-class rational slopes p/q!
    print("\n=== 2. Check full table for H-class probes (0/1, 2/1, -2/1, 4/1, -4/1, 2/3) ===")
    # Note: for a V-tangle (matching V), valid knot closures are H-class?
    # Wait: if T has matching V and v_w = D = (1,1), then Q(p/q) has matching H = (0,1)!
    # So ALL probe slopes p/q lie in H-class: p even, q odd!
    h_probes = [(0, 1), (2, 1), (-2, 1), (4, 1), (-4, 1), (2, 3), (-2, 3)]
    h_mods = {}
    for p, q in h_probes:
        cR = build_r_pq_fixed(p, q)
        dR, aR = check_curved_undirected(f"r({p}/{q})", *cR, w)
        h_mods[(p, q)] = (cR, dR, aR)

    d_curves = [(1, 1, 1), (1, 1, 2), (-1, 1, 1), (3, 1, 1), (1, 3, 1)]
    rows = []
    for sp_, sq_, n in d_curves:
        pP, cP = build_in_pq(sp_, sq_, n, 0)
        pQ, cQ = build_in_pq(sp_, sq_, n, 1)
        dP, aP = check_curved_undirected(f"i_{n}({sp_}/{sq_};P)", *cP, w)
        dQ, aQ = check_curved_undirected(f"i_{n}({sp_}/{sq_};Q)", *cQ, w)
        row = []
        for p, q in h_probes:
            cR, dR, aR = h_mods[(p, q)]
            d0, fP = exact_pair_poly(cR, dR, aR, cP, dP, aP, w)
            d1, fQ = exact_pair_poly(cR, dR, aR, cQ, dQ, aQ, w)
            assert d0 == d1
            assert sp.simplify(fP - fQ.subs(u, u**-1)) == 0
            # Note: compute exact diff = fP - fQ (NOT divided by Vt^2!)
            diff = sp.expand(fP - fQ)
            row.append(diff)
        rows.append(((sp_, sq_, n), row))
        print(f"  i_{n}({sp_}/{sq_}): " + " | ".join(
            f"{p}/{q}: {str(sp.simplify(x / Vt)).replace('**','^').replace(' ','') if x != 0 else '0'}"
            for (p, q), x in zip(h_probes, row)
        ))

    # Compute rank over Q(u) by substituting u = 3 (generic rational)
    M_num = sp.Matrix([[sp.simplify(x.subs(u, 3)) for x in row] for _, row in rows])
    print(f"\n  Matrix shape={M_num.shape}, rank at u=3: {M_num.rank()} / {len(d_curves)}")
    print("  Left nullspace (syzygies among curves across ALL 7 H-class probes):")
    ns = M_num.T.nullspace()
    for v in ns:
        print("   ", v.T)
    if not ns:
        print("    EMPTY!! FULL ROW RANK!!")

    # 3. Also check directly: why did 03_rational_closure_theorem.py get rank 4/5?
    # Print the EXACT rational-function relation for s = 3/1, n = 1!
    print("\n=== 3. Exact diff = fP - fQ (div by Vt) for i_1(3/1) across H-class probes ===")
    for (sp_, sq_, n), row in rows:
        if (sp_, sq_, n) == (3, 1, 1):
            for (p, q), x in zip(h_probes, row):
                det = abs(p * sq_ - q * sp_)
                print(f"  r({p:2d}/{q}) det={det}: (fP - fQ) = {sp.factor(x)}")


if __name__ == "__main__":
    main()
