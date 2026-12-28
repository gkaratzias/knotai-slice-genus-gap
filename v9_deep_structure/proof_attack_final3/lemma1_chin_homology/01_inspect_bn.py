"""Inspect exact structure of b_n, comparison with build_bn(n), and exact
homology representatives of Mor(r(p/q), b_n) for n=1,2 and p/q=1/1, 1/2.
"""
from __future__ import annotations

import sys
from collections import defaultdict
from pathlib import Path

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[3]
AUDIT = ROOT / "v9_deep_structure" / "counterexamples_and_audit"
sys.path.insert(0, str(AUDIT))

from test_general_slopes_and_B import build_in_pq
from test_zibrowius_pairing import (
    alg_alex,
    alg_dst,
    alg_elem,
    alg_mul,
    build_bn,
)
from verify_lemma_B_and_det2 import check_curved_undirected
from verify_transverse_det2 import build_r_pq_fixed

IDEM_NAME = {0: "a", 1: "b", 2: "c", 3: "d"}


def fmt_el(el):
    s, t, L = el
    if t == "e":
        return f"e_{IDEM_NAME[s]}"
    return f"{t}{L}({IDEM_NAME[s]}->{IDEM_NAME[alg_dst(el)]})"


def dump_bn(n: int, idems, arrows, title: str):
    print(f"\n=== {title} (n={n}, gens={len(idems)}, arrows={len(arrows)}) ===")
    out = defaultdict(list)
    for x, y, el in arrows:
        out[x].append((y, el))
    for i, idm in enumerate(idems):
        s = ", ".join(f"{fmt_el(el)}->{y}" for y, el in out[i])
        print(f"  {i:2d} [{IDEM_NAME[idm]}]: {s}")


def main():
    w_H = (1, -1, -1, 1)
    for n in (1, 2):
        pP, cP = build_in_pq(0, 1, n, 0)
        cb = build_bn(n)
        same_idems = (cP[0] == cb[0])
        same_arrows = (set(cP[1]) == set(cb[1]))
        print(f"n={n}: build_in_pq==build_bn? idems={same_idems}, arrows={same_arrows}, pP={pP}")
        dump_bn(n, *cP, "build_in_pq")
        if not (same_idems and same_arrows):
            dump_bn(n, *cb, "build_bn")

    # Also check how b_n relates to b_{n-1} by inspecting a single "unwinding"
    # i.e. compare aw and d2 of each generator of b_1, b_2, b_3
    print("\n=== Grading table (d2, cent_aw) for w_H and w_D ===")
    for w_name, w in [("w_H", (1, -1, -1, 1)), ("w_D", (1, -1, 1, -1))]:
        for n in (1, 2, 3):
            _, cP = build_in_pq(0, 1, n, 0)
            d2, aw = check_curved_undirected(f"b{n}_{w_name}", *cP, w)
            mid = (min(aw.values()) + max(aw.values())) / 2.0
            rows = [(i, IDEM_NAME[cP[0][i]], d2[i], int(round(aw[i] - mid))) for i in range(len(cP[0]))]
            print(f"  {w_name} b_{n}: {rows}")


if __name__ == "__main__":
    main()
