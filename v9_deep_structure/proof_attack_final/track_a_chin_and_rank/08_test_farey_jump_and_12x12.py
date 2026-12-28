"""Two key tests:
1. Verify that adding probes inside the missing Farey intervals (3/4, -3/4, 3/5)
   immediately raises the 12-slope H-class matrix rank from 9/12 to 12/12!
2. Test the FAREY-JUMP THEOREM for proving full column rank for ANY finite set S:
   For s_j = p_j / q_j (p_j even, q_j odd), let (a/b, c/d) be Farey neighbors of s_j
   (so p_j*d - q_j*c = -1 and p_j*b - q_j*a = +1; automatically a, c are odd!).
   Define r_m^+ = (c + 2m*p_j) / (d + 2m*q_j) and r_m^- = (a + 2m*p_j) / (b + 2m*q_j).
   Measure Delta_{r_m^+}(s) - Delta_{r_m^-}(s) (AND same-m symmetric version!)
   for s = s_j vs all other s != s_j!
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
    return sp.expand(sp.cancel((fP - fQ) / Vt**2))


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

    # 1. Verify 12/12 full column rank with 16 probes including 3/4, -3/4, 5/7, 1/4!
    probes = [
        (1, 1), (-1, 1), (3, 1), (-3, 1), (5, 1), (-5, 1),
        (1, 2), (-1, 2), (1, 3), (-1, 3), (3, 2), (-3, 2),
        (3, 4), (-3, 4), (5, 7), (1, 4),
    ]
    rows = []
    for p, q in probes:
        cR = build_r_pq_fixed(p, q)
        dR, aR = check_curved_undirected(f"r({p}/{q})", *cR, w)
        rows.append([exact_delta(cR, dR, aR, *s_mods[s], w, max_len=10) for s in s_12])

    M = sp.Matrix([[sp.simplify(e.subs(u, 3)) for e in r] for r in rows])
    rk = M.rank()
    print(f"=== 1. 12-slope H-class matrix (with 3/4, -3/4, 5/7, 1/4): shape={M.shape}, rank={rk}/12 ===")
    if rk < 12:
        labels = [f"{a}/{b}" for a, b in s_12]
        for v in M.nullspace():
            print("  NULL:", " + ".join(f"({c})*{lab}" for c, lab in zip(v, labels) if c != 0))
    else:
        print("  ASSERTED: FULL COLUMN RANK 12 / 12!!")

    # 2. Farey-jump test around s_j = 0/1:
    #    r_m^+ = 1 / (2m), r_m^- = -1 / (2m)  (both strictly bracketing 0/1!)
    print("\n=== 2. Farey-jump test: Delta_{1/2m}(s) + Delta_{-1/2m}(s) vs Delta_{1/2m}(s) - Delta_{-1/2m}(s) ===")
    test_s = [(0, 1), (2, 1), (-2, 1), (2, 3), (-2, 3), (4, 3), (2, 5), (4, 5)]
    for m in (1, 2, 3):
        cP_r = build_r_pq_fixed(1, 2 * m)
        dP_r, aP_r = check_curved_undirected("r+", *cP_r, w)
        cM_r = build_r_pq_fixed(-1, 2 * m)
        dM_r, aM_r = check_curved_undirected("r-", *cM_r, w)
        diffs = []
        for s in test_s:
            vp = exact_delta(cP_r, dP_r, aP_r, *s_mods[s], w, max_len=10)
            vm = exact_delta(cM_r, dM_r, aM_r, *s_mods[s], w, max_len=10)
            df = sp.expand(vp - vm)
            diffs.append(f"{s[0]}/{s[1]}:{df}")
        print(f"  m={m} (r=±1/{2*m}): " + " | ".join(diffs))

    # 3. Farey-jump test around s_j = 2/3:
    #    a/b = 1/2 (det(2/3, 1/2) = 4-3 = +1, 1/2 = 0.5 < 2/3)
    #    c/d = 1/1 (det(2/3, 1/1) = 2-3 = -1, 1/1 = 1.0 > 2/3)
    #    r_m^+ = (1 + 4m) / (1 + 6m) -> 2/3+,   r_m^- = (1 + 4m) / (2 + 6m) -> 2/3-
    #    Better symmetric: (1 + 2(m+1)) / (2 + 3(m+1)) etc. Try m = 0, 1, 2:
    print("\n=== 3. Farey-jump test around s_j = 2/3 ===")
    for m in (0, 1):
        p_plus, q_plus = 1 + 4 * m, 1 + 6 * m
        p_minus, q_minus = 1 + 4 * m, 2 + 6 * m
        # Note: r+ has det = -1 with 2/3; r- has det = +1 with 2/3
        cP_r = build_r_pq_fixed(p_plus, q_plus)
        dP_r, aP_r = check_curved_undirected("r+", *cP_r, w)
        cM_r = build_r_pq_fixed(p_minus, q_minus)
        dM_r, aM_r = check_curved_undirected("r-", *cM_r, w)
        row = []
        for s in test_s:
            vp = exact_delta(cP_r, dP_r, aP_r, *s_mods[s], w, max_len=10)
            vm = exact_delta(cM_r, dM_r, aM_r, *s_mods[s], w, max_len=10)
            row.append(f"{s[0]}/{s[1]}: ({vp}) vs ({vm})")
        print(f"  m={m} r+={p_plus}/{q_plus}, r-={p_minus}/{q_minus}:")
        for item in row:
            print(f"    {item}")


if __name__ == "__main__":
    main()
