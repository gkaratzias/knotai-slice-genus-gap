"""Inspect the EXACT 3-dimensional nullspace of the 14x12 matrix M_{p/q, s}
for H-class slopes s_12 = [0/1, 2/1, -2/1, 4/1, -4/1, 2/3, -2/3, 4/3, -4/3, 2/5, -2/5, 4/5]:
  1. WITHOUT delta grading (the u-only polynomial Delta_{p/q}(s, 1; u) / Vt^2)
  2. WITH exact delta grading delta^{d0(p/q, s)}!
  3. Check the EXACT d0(p/q, 4/3) - d0(p/q, 2/3) across ALL probes!
"""
from __future__ import annotations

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
    mdR = (min(dR.values()) + max(dR.values())) / 2.0
    mdP = (min(dP.values()) + max(dP.values())) / 2.0
    mdQ = (min(dQ.values()) + max(dQ.values())) / 2.0

    def poly(st, m2, md2):
        out = {}
        for (dd2, aw), cnt in st.items():
            if cnt == 0:
                continue
            d = dd2 / 2.0 - (md2 - mdR) / 2.0
            a = aw - (m2 - mR)
            out[d] = out.get(d, sp.Integer(0)) + sp.Integer(cnt) * u ** sp.Rational(a).limit_denominator(2)
        return {d: sp.expand(v) for d, v in out.items()}

    sP, sQ = poly(stP, mP, mdP), poly(stQ, mQ, mdQ)
    assert len(sP) == 1 and set(sP.keys()) == set(sQ.keys())
    d0 = next(iter(sP))
    fP, fQ = sP[d0], sQ[d0]
    assert sp.simplify(fP - fQ.subs(u, u**-1)) == 0
    return d0, sp.expand(sp.cancel((fP - fQ) / Vt**2))


def main():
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
        (1, 4), (5, 3),
    ]
    rows_u = []
    rows_d = []
    d_table = []
    for p, q in probes:
        cR = build_r_pq_fixed(p, q)
        dR, aR = check_curved_undirected(f"r({p}/{q})", *cR, w)
        ru, rd, dt = [], [], []
        for s in s_12:
            d0, quot = exact_delta(cR, dR, aR, *s_mods[s], w, max_len=10)
            ru.append(quot)
            rd.append((d0, quot))
            dt.append(d0)
        rows_u.append(ru)
        rows_d.append(rd)
        d_table.append(dt)

    # 1. Exact nullspace WITHOUT delta (at u = 3)
    Mu = sp.Matrix([[sp.simplify(e.subs(u, 3)) for e in r] for r in rows_u])
    print(f"=== 1. u-only matrix (u=3): shape={Mu.shape}, rank={Mu.rank()}/{len(s_12)} ===")
    labels = [f"{a}/{b}" for a, b in s_12]
    for v in Mu.nullspace():
        terms = [f"({c})*{lab}" for c, lab in zip(v, labels) if c != 0]
        print("  NULL:", " + ".join(terms))

    # 2. Check d0(p/q, s) differences for the nullspace pairs!
    print("\n=== 2. Check centered d0(p/q, s) for key pairs ===")
    i_23, i_43 = s_12.index((2, 3)), s_12.index((4, 3))
    i_25, i_45 = s_12.index((2, 5)), s_12.index((4, 5))
    i_21, i_41 = s_12.index((2, 1)), s_12.index((4, 1))
    print(f"  {'probe':>6s} | {'d(2/3)':>6s} {'d(4/3)':>6s} {'diff':>5s} | {'d(2/5)':>6s} {'d(4/5)':>6s} {'diff':>5s} | {'d(2/1)':>6s} {'d(4/1)':>6s} {'diff':>5s}")
    for (p, q), dt in zip(probes, d_table):
        print(f"  {f'{p}/{q}':>6s} | {dt[i_23]:6g} {dt[i_43]:6g} {dt[i_43]-dt[i_23]:+5g} | {dt[i_25]:6g} {dt[i_45]:6g} {dt[i_45]-dt[i_25]:+5g} | {dt[i_21]:6g} {dt[i_41]:6g} {dt[i_41]-dt[i_21]:+5g}")

    # 3. Check FULL BIGRADED matrix at u=3, delta=5 (using exact centered delta^{2*d0}!)
    d_sym = sp.Symbol("d")
    Md = sp.Matrix([
        [sp.simplify(e.subs(u, 3)) * sp.Rational(5) ** int(round(2 * d0)) for d0, e in r]
        for r in rows_d
    ])
    print(f"\n=== 3. FULL BIGRADED matrix (u=3, delta^2=5): shape={Md.shape}, rank={Md.rank()}/{len(s_12)} ===")
    if Md.nullspace():
        for v in Md.nullspace():
            terms = [f"({c})*{lab}" for c, lab in zip(v, labels) if c != 0]
            print("  BIGRADED NULL:", " + ".join(terms))
    else:
        print("  EMPTY NULLSPACE!! FULL COLUMN RANK 12/12 WITH DELTA GRADING!!")

    # 4. Also check pair (2/3, 4/3) at rational probe p/q = 1/3, 2/3... wait 3/4, 5/4, 7/4!
    print("\n=== 4. Test pair (2/3, 4/3) directly at non-trivial probes 3/4, 5/4, 7/4, 5/2, 7/2 ===")
    for p, q in [(3, 4), (5, 4), (7, 4), (5, 2), (7, 2)]:
        cR = build_r_pq_fixed(p, q)
        dR, aR = check_curved_undirected(f"r({p}/{q})", *cR, w)
        d23, q23 = exact_delta(cR, dR, aR, *s_mods[(2, 3)], w, max_len=10)
        d43, q43 = exact_delta(cR, dR, aR, *s_mods[(4, 3)], w, max_len=10)
        print(f"  r({p}/{q}): 2/3 -> (d={d23:g}) {q23}  |  4/3 -> (d={d43:g}) {q43}  |  sum_u={sp.expand(q23+q43)}")


if __name__ == "__main__":
    main()
