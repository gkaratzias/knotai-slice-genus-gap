"""Inspect exact generators, arrows, gradings of b_1, d_1, algebra multiplication,
and elementary walk formula for r(p/q) under w_H = (1, -1, -1, 1).
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[3]
AUDIT = ROOT / "v9_deep_structure" / "counterexamples_and_audit"
sys.path.insert(0, str(AUDIT))

from test_general_slopes_and_B import build_in_pq
from test_zibrowius_pairing import alg_alex, alg_dst, alg_elem, alg_mul, build_bn, build_dn
from verify_lemma_B_and_det2 import check_curved_undirected

IDEM = {0: "a", 1: "b", 2: "c", 3: "d"}
w_H = (1, -1, -1, 1)


def show(name, obj):
    idems, arrows = obj
    d2, aw = check_curved_undirected(name, idems, arrows, w_H)
    mid = (min(aw.values()) + max(aw.values())) / 2.0
    print(f"\n=== {name} ===")
    for i, idm in enumerate(idems):
        print(f"  {i} [{IDEM[idm]}]: d2={d2[i]}, aw={aw[i]} (cent={aw[i]-mid:+g})")
    for x, y, el in arrows:
        ea = alg_alex(el)
        dw = sum(ea[k] * w_H[k] for k in range(4))
        print(f"  {x}[{IDEM[idems[x]]}] --{el[1]}{el[2]}(src={IDEM[el[0]]},dst={IDEM[alg_dst(el)]},w={dw:+d})--> {y}[{IDEM[idems[y]]}]")


def main():
    show("b_1 (build_bn(1))", build_bn(1))
    show("d_1 (build_dn(1))", build_dn(1))
    _, cP0 = build_in_pq(0, 1, 1, 0)
    _, cQ0 = build_in_pq(0, 1, 1, 1)
    show("P0 = build_in_pq(0,1,1,0)", cP0)
    show("Q0 = build_in_pq(0,1,1,1)", cQ0)

    print("\n=== Algebra length-1 elements ===")
    for src in range(4):
        for typ in ("p", "q"):
            el = alg_elem(src, typ, 1)
            ea = alg_alex(el)
            dw = sum(ea[k] * w_H[k] for k in range(4))
            print(f"  {IDEM[src]} --{typ}1--> {IDEM[alg_dst(el)]}  alex={ea}  w_H={dw:+d}")


if __name__ == "__main__":
    main()
