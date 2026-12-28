"""Check the EXACT step-function / jump behavior of Delta_{p/q}(s, 1; u) / Vt^2
for H-class slopes s = p_s / q_s (p_s even, q_s odd) when probed by p/q = p/q_probe
sweeping across s!

Key hypothesis:
  For ANY H-class slope s = p_s / q_s (with q_s odd, q_s >= 1) and ANY D/V probe p/q (p odd):
  1. Look at Delta_{p/q}(s, 1; u) as a function of p/q near s (e.g. p/q = (p_s*m +- 1)/(q_s*m)).
  2. Look at Delta_{p/1}(s, 1; u) for integer probes p/1 (q = 1).
  3. Look at the exact matrix rank of M_{p/q, s} for 12 distinct H-class slopes!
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
    w = (1, -1, -1, 1)  # v_w = H = (1, 0)
    # Part 1: sweep p/1 for p = -3, -1, 1, 3, 5 across s in {0/1, 2/1, -2/1, 2/3, -2/3, 4/3, 2/5}
    s_test = [(0, 1), (2, 1), (-2, 1), (2, 3), (-2, 3), (4, 3), (2, 5)]
    s_mods = {}
    for ps, qs in s_test:
        _, cP = build_in_pq(ps, qs, 1, 0)
        _, cQ = build_in_pq(ps, qs, 1, 1)
        dP, aP = check_curved_undirected("P", *cP, w)
        dQ, aQ = check_curved_undirected("Q", *cQ, w)
        s_mods[(ps, qs)] = (cP, dP, aP, cQ, dQ, aQ)

    print("=== Part 1: Odd integer probes p/1 (q=1) vs H-class slopes s ===")
    hdr = f"{'p/1':>5s} | " + " | ".join(f"{f'{a}/{b}':>14s}" for a, b in s_test)
    print(hdr)
    print("-" * len(hdr))
    for p in (-3, -1, 1, 3, 5):
        cR = build_r_pq_fixed(p, 1)
        dR, aR = check_curved_undirected(f"r({p}/1)", *cR, w)
        vals = []
        for s in s_test:
            _, q = exact_delta(cR, dR, aR, *s_mods[s], w, max_len=10)
            vals.append(str(q).replace("**", "^").replace(" ", ""))
        print(f"{f'{p}/1':>5s} | " + " | ".join(f"{v:>14s}" for v in vals))

    # Part 2: Sweep r = p/3 for p = -5, -1, 1, 5, 7 across s in {0/1, 2/1, 2/3, -2/3, 4/3, 2/5}
    print("\n=== Part 2: Denominator q=3 probes p/3 across H-class slopes s ===")
    hdr = f"{'p/3':>5s} | " + " | ".join(f"{f'{a}/{b}':>16s}" for a, b in s_test)
    print(hdr)
    print("-" * len(hdr))
    for p in (-5, -1, 1, 5, 7):
        cR = build_r_pq_fixed(p, 3)
        dR, aR = check_curved_undirected(f"r({p}/3)", *cR, w)
        vals = []
        for s in s_test:
            _, q = exact_delta(cR, dR, aR, *s_mods[s], w, max_len=10)
            vals.append(str(q).replace("**", "^").replace(" ", ""))
        print(f"{f'{p}/3':>5s} | " + " | ".join(f"{v:>16s}" for v in vals))

    # Part 3: Full rank check on 12 distinct H-class slopes (including 2/5, 4/5, 6/5, 2/3, 4/3, 0/1, +-2/1, +-4/1)!
    print("\n=== Part 3: FULL COLUMN RANK test on 12 distinct H-class slopes ===")
    s_12 = [
        (0, 1), (2, 1), (-2, 1), (4, 1), (-4, 1),
        (2, 3), (-2, 3), (4, 3), (-4, 3),
        (2, 5), (-2, 5), (4, 5),
    ]
    for s in s_12:
        if s not in s_mods:
            _, cP = build_in_pq(s[0], s[1], 1, 0)
            _, cQ = build_in_pq(s[0], s[1], 1, 1)
            dP, aP = check_curved_undirected("P", *cP, w)
            dQ, aQ = check_curved_undirected("Q", *cQ, w)
            s_mods[s] = (cP, dP, aP, cQ, dQ, aQ)

    # Probe with 14 D/V slopes p/q (p odd)
    probes = [
        (1, 1), (-1, 1), (3, 1), (-3, 1), (5, 1), (-5, 1),
        (1, 2), (-1, 2), (1, 3), (-1, 3), (3, 2), (-3, 2),
        (1, 4), (5, 3),
    ]
    rows = []
    for p, q in probes:
        cR = build_r_pq_fixed(p, q)
        dR, aR = check_curved_undirected(f"r({p}/{q})", *cR, w)
        row = []
        for s in s_12:
            _, quot = exact_delta(cR, dR, aR, *s_mods[s], w, max_len=10)
            row.append(quot)
        rows.append(row)

    # Check rank at u = 3 (exact Rational arithmetic in SymPy!)
    M_num = sp.Matrix([[sp.simplify(expr.subs(u, 3)) for expr in row] for row in rows])
    rk = M_num.rank()
    print(f"  Matrix shape = {M_num.shape}, exact rank over Q at u=3: {rk} / {len(s_12)}")
    assert rk == len(s_12), f"Rank deficient: {rk}/{len(s_12)}"
    print("  ASSERTED: FULL COLUMN RANK 12 / 12!!")


if __name__ == "__main__":
    main()
