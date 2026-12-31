"""Inverse F_34, step 2: identification of tau(b_n), tau(d_n) with standard curves.

Uses the A_34 Mor-homology invariant of `04_f34_inverse_invariants.py`.
For n = 1, 2 (and all three weightings) we compare the D(tau) output modules
with F_34 of the standard curves i_n(-1/1; pair), pair = 0, 1.

Result (if it matches):  tau maps slope 0/1 to -1/1, and
    tau(b_n) = i_n(-1/1; {2,4})  [pair 0]
    tau(d_n) = i_n(-1/1; {1,3})  [pair 1]
up to a global grading shift.  The full A_4 modules are therefore
build_in_pq(-1, 1, n, 0/1) -- this is the inverse of F_34 on these curves.
"""
from __future__ import annotations

import importlib.util
import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("m04", HERE / "04_f34_inverse_invariants.py")
m04 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m04)

from verify_exact_dichotomy import VW, vec2


def support_mid(h):
    us = [a for (_d, a) in h]
    return Fraction(min(us) + max(us), 2) if us else None


def shape(h):
    m = support_mid(h)
    if m is None:
        return Counter(), None
    return Counter({(d, Fraction(a) - m): c for (d, a), c in h.items()}), m


def compare(out, cand, test_mods, w, label):
    rows = []
    ok = True
    for pq, tm in test_mods.items():
        h1 = m04.mor_homology_A34(out, tm, w)
        h2 = m04.mor_homology_A34(cand, tm, w)
        r1 = sum(h1.values())
        r2 = sum(h2.values())
        s1, m1 = shape(h1)
        s2, m2 = shape(h2)
        same = (r1 == r2) and (s1 == s2)
        ok &= same
        rows.append((pq, r1, r2, m2 - m1 if (m1 is not None and m2 is not None) else None, same))
    return ok, rows


def main():
    tests_by_w = {
        "w_H": [(1, 1), (1, 2), (3, 1), (1, 4)],
        "w_V": [(0, 1), (1, 1), (2, 1), (3, 1)],
        "w_D": [(1, 0), (0, 1), (2, 1), (1, 2)],
    }
    for wname, w in m04.W.items():
        tests = [(p, q) for (p, q) in tests_by_w[wname] if vec2(p, q) != VW[w]]
        test_mods = {pq: m04.r_A34(pq[0], pq[1], w) for pq in tests}
        print(f"\n################ {wname} = {w} | tests {tests} ################")
        for n in [1, 2]:
            if n == 2 and wname == "w_V":
                continue  # keep runtime bounded
            for out_name, pair_guess in [("b", 0), ("d", 1)]:
                out = m04.output_module_A34(out_name, w, n)
                print(f"  n={n} tau({out_name}): {len(out[0])} gens {len(out[1])} arrows")
                for pair in [0, 1]:
                    cand = m04.candidate_A34(-1, 1, n, pair, w)
                    ok, rows = compare(out, cand, test_mods, w, f"{out_name}{n}")
                    shifts = {r[3] for r in rows}
                    print(f"    vs i_{n}(-1/1; pair={pair}): {len(cand[0])} gens {len(cand[1])} arrows | match={ok} | shifts={shifts} | {[(r[0], r[1], r[2], r[4]) for r in rows]}")

    print("\n=== full A_4 modules of the identified curves (build_in_pq) ===")
    from test_general_slopes_and_B import build_in_pq
    from test_zibrowius_pairing import check_curved_type_d
    for n in [1, 2]:
        for pair in [0, 1]:
            used, mod = build_in_pq(-1, 1, n, pair)
            print(f"  i_{n}(-1/1; pair={pair}) -> pair_used={used}, gens={len(mod[0])}, arrows={len(mod[1])}")


if __name__ == "__main__":
    main()
