"""Inspect the exact type D structure of i_n(0/1; {2,3}) (= b_n) and the exact
complex/homology Mor(r(p/q), b_n) for w=(1,-1,-1,1) to find the exact
mechanism behind:
  (1a) HF(r(p/q), i_n(s; P)) == chi_n(u) * HF(r(p/q), i_1(s; P))  (v_s == v_w)
       HF(r(p/q), i_n(s; P)) == n * HF(r(p/q), i_1(s; P))         (v_s != v_w)
  (1b) HF(i_m(s1), i_n(s2; Q)) == m * chi_n(u) * Vt * HF(r(s1), i_1(s2; Q))
       (when v_{s1} != v_w == v_{s2})
"""
from __future__ import annotations

import sys
from pathlib import Path

import sympy as sp

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[3]
AUDIT = ROOT / "v9_deep_structure" / "counterexamples_and_audit"
sys.path.insert(0, str(AUDIT))

from test_general_slopes_and_B import build_in_pq
from verify_lemma_B_and_det2 import check_curved_undirected

IDEM_NAME = {0: "a", 1: "b", 2: "c", 3: "d"}


def dump_curve(label, idems, arrows, d2, aw):
    print(f"\n--- {label} (n_gen={len(idems)}, n_arr={len(arrows)}) ---")
    print(f"  d2 range: [{min(d2.values())}, {max(d2.values())}], aw range: [{min(aw.values())}, {max(aw.values())}]")
    mid_a = (min(aw.values()) + max(aw.values())) / 2.0
    for i, idm in enumerate(idems):
        outs = [f"{el[1]}{el[2]}({el[0]})->{v}" for (u, v, el) in arrows if u == i]
        print(f"  gen {i:2d} [{IDEM_NAME[idm]}] d2={d2[i]:2d} aw={aw[i]:3d} (cent={aw[i]-mid_a:+5.1f}) : {', '.join(outs)}")


def main():
    w_H = (1, -1, -1, 1)  # v_w = H = v_{0/1}
    w_D = (1, -1, 1, -1)  # v_w = D != v_{0/1}

    for n in (1, 2):
        pP, cP = build_in_pq(0, 1, n, 0)
        d2, aw = check_curved_undirected(f"b_{n} (w_H)", *cP, w_H)
        dump_curve(f"b_{n} = i_{n}(0/1; {pP}) with w_H={w_H} (v_s == v_w)", *cP, d2, aw)

    pP, cP = build_in_pq(0, 1, 2, 0)
    d2, aw = check_curved_undirected("b_2 (w_D)", *cP, w_D)
    dump_curve(f"b_2 = i_2(0/1; {pP}) with w_D={w_D} (v_s != v_w)", *cP, d2, aw)


if __name__ == "__main__":
    main()
