"""Sanity check of the single-curve / pair identities in w_V and w_D.

The main cocycle scripts (01, 06-09) were run in w_H = (1,-1,-1,1).  This
script repeats the single-curve identity check of `01_single_curve_identity.py`
in the other two balanced weightings

    w_V = (1,1,-1,-1),      w_D = (1,-1,1,-1),

for admissible slopes/probes: vec2(p,q) = (q mod 2, p mod 2) must differ from
VW[w] (the same admissibility condition as in `verify_exact_dichotomy.py`).
Inadmissible pairs fail `check_curved_undirected` (grading mismatch); that is
the known out-of-scope behaviour and they are excluded here.

Checks, for s, pq admissible, pq not parallel to s, n in {1,2,3}:

    u_P = HF(r(pq), i_n(s;P)) == n (u + u^-1) u_r
    u_Q = HF(r(pq), i_n(s;Q)) == n (u + u^-1) u_r
    u_P == u_Q
    u_P + u_Q == 2n (u + u^-1) u_r

This is a finite sanity check (not a proof); it addresses the question whether
the cocycle identities are w_H-specific or hold in all three balanced weightings.
"""
from __future__ import annotations

import importlib.util
import sys
from collections import Counter
from pathlib import Path

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
AUDIT = ROOT / "v9_deep_structure" / "counterexamples_and_audit"
sys.path.insert(0, str(AUDIT))

spec = importlib.util.spec_from_file_location("m01", HERE / "01_single_curve_identity.py")
m01 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m01)

from test_general_slopes_and_B import build_in_pq

W = {
    "w_H": (1, -1, -1, 1),
    "w_V": (1, 1, -1, -1),
    "w_D": (1, -1, 1, -1),
}
VW = {
    (1, -1, 1, -1): (1, 1),
    (1, 1, -1, -1): (0, 1),
    (1, -1, -1, 1): (1, 0),
}


def vec2(p: int, q: int):
    return (q % 2, p % 2)


SLOPES = [(1, 0), (0, 1), (1, 1), (-1, 1), (1, 2), (-1, 2), (3, 2), (1, 3),
          (3, 1), (2, 1), (1, 4), (3, 4), (2, 3), (5, 2), (4, 1)]
PROBES = [(1, 0), (1, 1), (-1, 1), (1, 2), (-1, 2), (3, 2), (1, 3), (3, 1),
          (2, 1), (3, 4), (5, 2), (1, 4), (2, 3), (0, 1), (4, 1)]
NS = (1, 2, 3)


def parallel(a, b):
    return a[0] * b[1] == a[1] * b[0]


def main() -> int:
    grand_total = 0
    grand_bad = 0
    for wn, w in W.items():
        excl = VW[w]
        slopes = [s for s in SLOPES if vec2(*s) != excl]
        probes = [p for p in PROBES if vec2(*p) != excl]
        # keep the lists moderate and deterministic
        slopes = slopes[:5]
        probes = probes[:7]
        print(f"\n===== {wn} = {w}  (excluded v = {excl}) =====")
        print("  slopes:", slopes)
        print("  probes:", probes)
        total = okP = okQ = okpair = ok_same = 0
        bad = []
        for s in slopes:
            rs = m01.build_r_pq_safe(*s)
            for n in NS:
                _, cP = build_in_pq(s[0], s[1], n, 0)
                _, cQ = build_in_pq(s[0], s[1], n, 1)
                for pq in probes:
                    if parallel(pq, s):
                        continue
                    rpq = m01.build_r_pq_safe(*pq)
                    uP = m01.exact_u_dict(rpq, cP, w)
                    uQ = m01.exact_u_dict(rpq, cQ, w)
                    ur = m01.exact_u_dict(rpq, rs, w)
                    pred = Counter()
                    for a, m in ur.items():
                        pred[a + 1] += n * m
                        pred[a - 1] += n * m
                    pair = Counter(uP)
                    for a, m in uQ.items():
                        pair[a] += m
                    pair_pred = Counter()
                    for a, m in ur.items():
                        pair_pred[a + 1] += 2 * n * m
                        pair_pred[a - 1] += 2 * n * m
                    total += 1
                    if dict(uP) == dict(pred):
                        okP += 1
                    else:
                        bad.append(("P", s, n, pq, dict(uP), dict(pred)))
                    if dict(uQ) == dict(pred):
                        okQ += 1
                    else:
                        bad.append(("Q", s, n, pq, dict(uQ), dict(pred)))
                    if dict(uP) == dict(uQ):
                        ok_same += 1
                    if dict(pair) == dict(pair_pred):
                        okpair += 1
            print(f"    done s={s[0]}/{s[1]}")
        print(f"  total cases: {total}")
        print(f"  u_P == n(u+u^-1)u_r : {okP}/{total}")
        print(f"  u_Q == n(u+u^-1)u_r : {okQ}/{total}")
        print(f"  u_P == u_Q          : {ok_same}/{total}")
        print(f"  pair identity       : {okpair}/{total}")
        if bad:
            print("  FAILURES (first 5):")
            for b in bad[:5]:
                print("   ", b)
        grand_total += total
        grand_bad += len(bad)

    print(f"\nGRAND TOTAL: {grand_total} cases, {grand_bad} failures")
    if grand_bad == 0:
        print("ALL WEIGHTING CHECKS PASS (EXIT = 0)")
        return 0
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
