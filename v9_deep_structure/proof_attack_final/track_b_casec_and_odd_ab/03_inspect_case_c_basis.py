"""Print the exact homology basis / minimal-delta distribution by morphism length
for r(0/1) vs r(2/1), i_1(0/1; {2,3}) vs i_1(2/1; {2,3}), and i_1(0/1; {2,3}) vs i_1(2/1; {1,4}).
"""
from __future__ import annotations

import sys
from collections import Counter
from pathlib import Path

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[3]
AUDIT = ROOT / "v9_deep_structure" / "counterexamples_and_audit"
sys.path.insert(0, str(AUDIT))

from test_general_slopes_and_B import build_in_pq
from test_zibrowius_pairing import alg_alex, alg_dst, alg_mul
from verify_lemma_B_and_det2 import check_curved_undirected
from verify_transverse_det2 import build_r_pq_fixed


def basis_and_morphisms_info(name, c1, c2, w, max_len=3):
    id1, df1 = c1
    id2, df2 = c2
    d1, a1 = check_curved_undirected("c1", id1, df1, w)
    d2, a2 = check_curved_undirected("c2", id2, df2, w)
    m1 = (min(a1.values()) + max(a1.values())) / 2.0
    m2 = (min(a2.values()) + max(a2.values())) / 2.0
    # Count basis elements of Mor(c1, c2) by (delta, A_w, length)
    # Using exact alg elements from test_zibrowius_pairing
    from verify_all_mor import all_alg_basis
    alg_b = all_alg_basis(max_len)
    l1 = list(id1.keys()) if isinstance(id1, dict) else list(range(len(id1)))
    l2 = list(id2.keys()) if isinstance(id2, dict) else list(range(len(id2)))
    get_i1 = (lambda g: id1[g]) if isinstance(id1, dict) else (lambda g: id1[g])
    get_i2 = (lambda g: id2[g]) if isinstance(id2, dict) else (lambda g: id2[g])

    by_len_u = {}
    for g1 in l1:
        i1 = get_i1(g1)
        for g2 in l2:
            i2 = get_i2(g2)
            for (src, ln, kind), elem in alg_b:
                if src == i1 and alg_dst(elem) == i2:
                    dd = d2[g2] - d1[g1] + ln / 2.0
                    if abs(dd - 0.5) < 1e-9 or abs(dd - 0.0) < 1e-9:
                        aw = (a2[g2] - m2) - (a1[g1] - m1) + alg_alex(elem, w)
                        key = (dd, ln)
                        by_len_u.setdefault(key, Counter())[int(round(aw))] += 1
    print(f"  === {name} ===")
    for (dd, ln), cnt in sorted(by_len_u.items()):
        print(f"    delta={dd:g}, len={ln}: tot={sum(cnt.values()):2d}, u={dict(sorted(cnt.items()))}")


def main():
    w = (1, -1, 1, -1)
    r0 = build_r_pq_fixed(0, 1)
    r2 = build_r_pq_fixed(2, 1)
    _, b1 = build_in_pq(0, 1, 1, 0)
    _, qA = build_in_pq(2, 1, 1, 0)
    _, qB = build_in_pq(2, 1, 1, 1)
    basis_and_morphisms_info("r(0/1) vs r(2/1)", r0, r2, w, max_len=3)
    basis_and_morphisms_info("i_1(0/1; {2,3}) vs i_1(2/1; {2,3})", b1, qA, w, max_len=3)
    basis_and_morphisms_info("i_1(0/1; {2,3}) vs i_1(2/1; {1,4})", b1, qB, w, max_len=3)


if __name__ == "__main__":
    main()
