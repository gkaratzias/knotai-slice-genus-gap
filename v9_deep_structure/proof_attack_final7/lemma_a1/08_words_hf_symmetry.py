"""Words tau^m (m = 1,2,3): HF-level block symmetry.

By 07, tau^m(b_n) = i_n(-m/1; pair 0) and tau^m(d_n) = i_n(-m/1; pair 1)
(pair determined by the puncture permutation (3 4)^m).  Here we check, at the
homology level, that the conjugate pair is symmetric about one centre for
m = 1, 2, 3, n = 1, 2 and all three weightings, with the individual b/d shifts
cancelling in the pair.
"""
from __future__ import annotations

import importlib.util
import sys
import time
from collections import Counter
from fractions import Fraction
from pathlib import Path

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
AUDIT = ROOT / "v9_deep_structure" / "counterexamples_and_audit"
sys.path.insert(0, str(AUDIT))

from test_general_slopes_and_B import build_in_pq
from test_zibrowius_pairing import check_curved_type_d
from verify_all_mor import compute_mor_exact_stable
from verify_transverse_det2 import build_r_pq_fixed
from verify_lemma_B_and_det2 import check_curved_undirected
from verify_exact_dichotomy import VW, vec2

W = {"w_H": (1, -1, -1, 1), "w_V": (1, 1, -1, -1), "w_D": (1, -1, 1, -1)}
PROBES = {
    "w_H": [(1, 1), (1, 2), (3, 1)],
    "w_V": [(0, 1), (1, 1), (2, 1)],
    "w_D": [(1, 0), (0, 1), (2, 1)],
}


def u_support(st):
    u = Counter()
    for (dd, aw), c in st.items():
        u[Fraction(aw)] += int(c)
    return u


def mid(aw):
    return Fraction(min(aw.values()) + max(aw.values()), 2)


def main():
    t0 = time.time()
    all_ok = True
    for wname, w in W.items():
        probes = [(p, q) for (p, q) in PROBES[wname] if vec2(p, q) != VW[w]]
        print(f"\n################ {wname} = {w} ################")
        for n in [1, 2]:
            # build per m below
            for m in [1, 2, 3]:
                mods = {}
                for pair in [0, 1]:
                    _, mod = build_in_pq(-m, 1, n, pair)
                    idems, arrows = mod
                    d2, aw = check_curved_type_d(f"i_{n}", idems, arrows, alex_weights=w)
                    mods[pair] = (idems, arrows, d2, aw)
                for (p, q) in probes:
                    r_idems, r_arrows = build_r_pq_fixed(p, q)
                    rd2, raw = check_curved_undirected(f"r({p}/{q})", r_idems, r_arrows, w)
                    mr = mid(raw)
                    rawc = {k: v - mr for k, v in raw.items()}
                    sup = {}
                    for pair in [0, 1]:
                        idems, arrows, d2, aw = mods[pair]
                        st, _, _ = compute_mor_exact_stable(
                            r_idems, r_arrows, rd2, rawc, idems, arrows, d2, aw,
                            max_len=14, alex_weights=w,
                        )
                        sup[pair] = u_support(st)
                    pair_u = sup[0] + sup[1]
                    cpair = Fraction(min(pair_u) + max(pair_u), 2) if pair_u else None
                    sym = all(pair_u.get(2 * cpair - v, 0) == c for v, c in pair_u.items()) if pair_u else True
                    mb = Fraction(min(sup[0]) + max(sup[0]), 2) if sup[0] else None
                    md = Fraction(min(sup[1]) + max(sup[1]), 2) if sup[1] else None
                    all_ok &= sym
                    print(f"  n={n} m={m} r({p}/{q}): mid(b)={mb} mid(d)={md} pair_mid={cpair} sym={sym} rank={sum(pair_u.values())}")
    print(f"\nALL pair_sym = {all_ok}  (elapsed {time.time()-t0:.1f}s)")


if __name__ == "__main__":
    main()
