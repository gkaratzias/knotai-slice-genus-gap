"""Inverse F_34, step 3: homology-level check using the identified full A_4 modules.

`05_inverse_f34_identification.py` identifies (via A_34 Mor homology)

    tau(b_n) = i_n(-1/1; {2,4})   [pair 0]
    tau(d_n) = i_n(-1/1; {1,3})   [pair 1]

up to a global grading shift.  The full A_4 modules are therefore
`build_in_pq(-1, 1, n, 0/1)`.

Here we compute, for n = 1, 2 and all three weightings, the HF pairings with the
canonical rational curves r(p/q)_can (aw shifted so that the r-midpoint is 0):

    HF(r(p/q)_can, tau(b_n)) ,  HF(r(p/q)_can, tau(d_n)) ,  their sum.

We check:
  * the sum (the conjugate pair) is symmetric about a single centre;
  * the individual b and d supports are shifted by +/- m under w_D and cancel;
  * the pair centre under w_H is shifted by the same constant as the module
    grading identification (global lift difference -1).
"""
from __future__ import annotations

import importlib.util
import sys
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

spec = importlib.util.spec_from_file_location("m04", HERE / "04_f34_inverse_invariants.py")
m04 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m04)

W = {"w_H": (1, -1, -1, 1), "w_V": (1, 1, -1, -1), "w_D": (1, -1, 1, -1)}
PROBES = {
    "w_H": [(1, 1), (1, 2), (3, 1), (1, 4)],
    "w_V": [(0, 1), (1, 1), (2, 1), (3, 1)],
    "w_D": [(1, 0), (0, 1), (2, 1), (1, 2)],
}


def u_support(st):
    u = Counter()
    for (dd, aw), c in st.items():
        u[Fraction(aw)] += int(c)
    return u


def mid(aw):
    return Fraction(min(aw.values()) + max(aw.values()), 2)


def cfmt(ctr):
    return "{" + ", ".join(f"{k}:{v}" for k, v in sorted(ctr.items())) + "}"


def main():
    print("HF(r(p/q)_can, i_n(-1/1; pair)):  pair = 0 (={2,4}) for tau(b_n),  pair = 1 (={1,3}) for tau(d_n)")
    print("r(p/q)_can = library r(p/q) with aw shifted so its midpoint is 0.\n")
    for wname, w in W.items():
        print(f"################ {wname} = {w} ################")
        probes = [(p, q) for (p, q) in PROBES[wname] if vec2(p, q) != VW[w]]
        for n in [1, 2]:
            mods = {}
            for pair in [0, 1]:
                _, mod = build_in_pq(-1, 1, n, pair)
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
                sym = all(pair_u.get(2 * cpair - v, 0) == m for v, m in pair_u.items()) if pair_u else True
                mb = Fraction(min(sup[0]) + max(sup[0]), 2) if sup[0] else None
                md = Fraction(min(sup[1]) + max(sup[1]), 2) if sup[1] else None
                print(
                    f"  n={n} r({p}/{q}): mid(b)={mb} mid(d)={md} | pair_mid={cpair} sym={sym} rank={sum(pair_u.values())}"
                )
                print(f"      pair_u = {cfmt(pair_u)}")


if __name__ == "__main__":
    main()
