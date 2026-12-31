"""Lemma A.1, step 2: n = 1, 2, 3 and the correct *set* symmetry statement.

Finding from step 1 (`01_full_reduction_midpoint.py`): under w_D the individual
midpoints of tau(b_1) and tau(d_1) are -1/2 and +1/2.  This is NOT a failure of
Lemma A.1 once the lemma is stated for the reference *block* (the union of the
reference curves), not for each curve separately:

  * r(tau(b_n)) = tau(d_n)  =>  the pair {tau(b_n), tau(d_n)} is conjugate,
    hence symmetric about its common centre c, even when the individual
    midpoints are c +/- m;
  * r(tau(r_X)) = tau(r_{X^{-1}}) => the rational reference curves are closed
    under r, hence symmetric about the same centre c.

This script verifies that for n = 1, 2, 3 and all three weightings:
  - the A_4 lifts match the closed formula for b_n / d_n (01_check_mcg_pullback);
  - tau(b_n) and tau(d_n) are conjugate (absolute multiset relation
    multiset(tau(d_n)) == -multiset(tau(b_n)));
  - the reference block {tau(r_1), tau(b_n), tau(d_n)} is symmetric about 0.
"""
from __future__ import annotations

import importlib.util
import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("m01", HERE / "01_full_reduction_midpoint.py")
m01 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m01)
ALL_W = m01.ALL_W


def b_gens_formula(n):
    """Generator gradings of b_n from 01_check_mcg_pullback.check_b_n_and_d_n_figure61."""
    gs = [(0, n, n, 0), (0, -n, -n, 0)]
    for k in range(n):
        gs += [
            (0, n - 1 - k, n - k, 0),
            (0, n - k, n - 1 - k, 0),
            (0, -(n - 1 - k), -(n - k), 0),
            (0, -(n - k), -(n - 1 - k), 0),
        ]
    return gs


def canon(g):
    return tuple(int(x - g[0]) for x in g)


def check_lifts(n):
    expected = {
        "b": Counter(canon(g) for g in b_gens_formula(n)),
        "d": Counter(canon((g[1], g[0], g[3], g[2])) for g in b_gens_formula(n)),
    }
    for name in ["b", "d"]:
        gens, rev, bad = m01.build_lift(name, n)
        got = Counter(canon(g["alex"]) for g in gens.values())
        assert got == expected[name], f"{name} n={n}: lift gradings do not match formula"
        assert not bad, f"{name} n={n}: Z^4-inconsistent grading"
        deltas = Counter(g["delta"] for g in gens.values())
        want_deltas = Counter({Fraction(-1, 2): 1, Fraction(0): 4 * n, Fraction(1, 2): 1})
        assert deltas == want_deltas, f"{name} n={n}: delta multiset {deltas} != {want_deltas}"
    return True


def phi_counter(rem, w):
    return Counter(m01.phi_w(g["alex"], w) for g in rem.values())


def is_symmetric_about_zero(ctr):
    return all(ctr.get(-v, 0) == c for v, c in ctr.items())


def main():
    print("=== CHECK A: A_4 lifts of b_n, d_n match closed formula for n=1,2,3 ===")
    for n in [1, 2, 3]:
        check_lifts(n)
        print(f"  n={n}: b_n and d_n lifts OK (alex multiset, Z^4 consistency, delta multiset)")

    print("\n=== CHECK B: tau(b_n), tau(d_n), tau(r_1) after F_43 + D(tau) + full cancellation ===")
    all_ok = True
    for wname, w in ALL_W:
        print(f"\n  --- {wname} = {w} ---")
        r_rem, _ = m01.tensor_and_reduce("r1")
        cr = phi_counter(r_rem, w)
        print(f"    tau(r_1): {len(r_rem)} gens, vals={dict(sorted(cr.items()))}, sym0={is_symmetric_about_zero(cr)}")
        for n in [1, 2, 3]:
            rb, _ = m01.tensor_and_reduce("b", n)
            rd, _ = m01.tensor_and_reduce("d", n)
            cb = phi_counter(rb, w)
            cd = phi_counter(rd, w)
            neg_b = Counter({-v: c for v, c in cb.items()})
            conjugate = cd == neg_b
            pair = cb + cd
            block = cr + pair
            pair_sym = is_symmetric_about_zero(pair)
            block_sym = is_symmetric_about_zero(block)
            mb = Fraction(min(cb) + max(cb), 2)
            md = Fraction(min(cd) + max(cd), 2)
            mr = Fraction(min(cr) + max(cr), 2)
            print(
                f"    n={n}: |tau(b)|={len(rb)} |tau(d)|={len(rd)}  mid(b)={mb} mid(d)={md} mid(r)={mr}  "
                f"tau(d)==-tau(b): {conjugate}  pair_sym0={pair_sym}  block_sym0={block_sym}"
            )
            all_ok &= conjugate and pair_sym and block_sym

    print("\n=== VERDICT ===")
    if all_ok:
        print("  For n=1,2,3 and all weightings:")
        print("   - tau(d_n) = -tau(b_n) (conjugate curve pair),")
        print("   - the pair and the full reference block are symmetric about 0,")
        print("   - individual b/d midpoints may be shifted (w_D: -1/2, +1/2) but cancel in the pair.")
        print("  => Lemma A.1 holds for the reference BLOCK (common centre c(tau,w)=0).")
    else:
        print("  FAILURE: some block/pair symmetry check failed (see above).")


if __name__ == "__main__":
    main()
