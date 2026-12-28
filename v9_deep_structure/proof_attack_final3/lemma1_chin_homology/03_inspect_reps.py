"""Inspect exact homology representatives of:
  1. Mor(b_1, b_2) under w_H
  2. Mor(r(1/1), b_1) and Mor(r(1/1), b_2) under w_H
  3. Mor(r(1/2), b_1) and Mor(r(1/2), b_2) under w_D
to see the exact algebraic mechanism of chi_n(u) and n.
"""
from __future__ import annotations

import sys
from collections import defaultdict
from pathlib import Path

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[3]
AUDIT = ROOT / "v9_deep_structure" / "counterexamples_and_audit"
sys.path.insert(0, str(AUDIT))
TRACK1 = ROOT / "v9_deep_structure" / "proof_attack_final2" / "track1_chin_gamma02_fullrank"
sys.path.insert(0, str(TRACK1))

from test_general_slopes_and_B import build_in_pq
from verify_lemma_B_and_det2 import check_curved_undirected
from verify_transverse_det2 import build_r_pq_fixed

import importlib.util
spec = importlib.util.spec_from_file_location("m04", TRACK1 / "04_track1_b1_and_bn_mechanism.py")
m04 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m04)
mor_homology_reps = m04.mor_homology_reps


def show_reps(name, c1, c2, w, max_len=6, max_d=1.5):
    d1, a1 = check_curved_undirected(name + "_1", *c1, w)
    d2, a2 = check_curved_undirected(name + "_2", *c2, w)
    m1 = (min(a1.values()) + max(a1.values())) / 2.0
    m2 = (min(a2.values()) + max(a2.values())) / 2.0
    reps = mor_homology_reps(*c1, d1, a1, *c2, d2, a2, w, max_len=max_len)
    print(f"\n=== {name} ===")
    for (dd2, aw), descs in sorted(reps.items()):
        if dd2 / 2.0 <= max_d:
            print(f"  d={dd2/2:g}, cent_aw={aw - (m2 - m1):+4.1f} (dim={len(descs)}):")
            for d in descs:
                print(f"    {d}")


def main():
    w_H = (1, -1, -1, 1)
    w_D = (1, -1, 1, -1)
    _, cB1 = build_in_pq(0, 1, 1, 0)
    _, cB2 = build_in_pq(0, 1, 2, 0)
    show_reps("Mor(b_1, b_2) [w_H]", cB1, cB2, w_H, max_len=6, max_d=1.0)
    show_reps("Mor(r(1/1), b_1) [w_H]", build_r_pq_fixed(1, 1), cB1, w_H, max_len=6, max_d=1.5)
    show_reps("Mor(r(1/1), b_2) [w_H]", build_r_pq_fixed(1, 1), cB2, w_H, max_len=6, max_d=1.5)
    show_reps("Mor(r(1/2), b_1) [w_D]", build_r_pq_fixed(1, 2), cB1, w_D, max_len=6, max_d=1.5)
    show_reps("Mor(r(1/2), b_2) [w_D]", build_r_pq_fixed(1, 2), cB2, w_D, max_len=6, max_d=1.5)


if __name__ == "__main__":
    main()
