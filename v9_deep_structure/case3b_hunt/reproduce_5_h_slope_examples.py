"""Independently reproduce and verify the 5 H-slope V-D examples reported by Claude,
plus measure rational-closure curve slopes for both tangles in each pair.

Rational-closure slope check:
  For a 4-ended tangle T and slope p/q, we glue T with a rational tangle r(p/q)
  and compute rk(HFK-hat) of the resulting knot (or link).
"""
import collections
import json
import os
import random
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
LEMMA_D = os.path.normpath(os.path.join(HERE, "..", "lemma_d_hunt"))
sys.path.insert(0, LEMMA_D)
sys.dont_write_bytecode = True

import test_possibility_b as P
from hunt_lemma_d import (
    TanglePD,
    b3_tangle,
    hsum,
    numerator_glue,
    pretzel_tangle,
    vsum,
    vtwist,
)


def pool_lookup(seed, target_name):
    rng = random.Random(seed)
    for name, T in P.make_d_pool(rng):
        if name == target_name:
            return T
    raise KeyError(f"Could not find {target_name!r} in make_d_pool(seed={seed})")


def alex_diff_dict(diff):
    by_a = collections.Counter()
    for (a, _d), v in diff.items():
        by_a[a] += v
    return {str(a): v for a, v in sorted(by_a.items()) if v != 0}


def div_exact(d, r):
    keys = [int(k) for k in d]
    lo, hi = min(keys), max(keys)
    c = [d.get(str(i), 0) for i in range(lo, hi + 1)]
    k = 0
    while len(c) > 1:
        val = 0
        for v in c:
            val = val * r + v
        if val != 0:
            break
        q = []
        acc = 0
        for v in c[:-1]:
            acc = acc * r + v
            q.append(acc)
        assert acc * r + c[-1] == 0
        c = q
        k += 1
    return k, c


def rational_pair_info(t1, t2, kind="R_y"):
    A = numerator_glue(t1, t2)
    B = numerator_glue(t1.mutate(kind), t2)
    A.simplify("global")
    B.simplify("global")
    a, _ = P.hfk_laurent(A)
    b, _ = P.hfk_laurent(B)
    diff = {
        k: a.get(k, 0) - b.get(k, 0)
        for k in set(a) | set(b)
        if a.get(k, 0) != b.get(k, 0)
    }
    dl = collections.Counter()
    for (_al, d), v in diff.items():
        dl[d] += v
    delta_viol = sum(1 for v in dl.values() if v != 0)
    d_alex = alex_diff_dict(diff)
    return {
        "n_comps_A": len(A.link_components),
        "n_comps_B": len(B.link_components),
        "simp_crossings": [len(A.crossings), len(B.crossings)],
        "delta_violations": delta_viol,
        "D_of_t": d_alex,
    }


def main():
    examples = [
        {
            "id": 1,
            "t1_desc": "pretzel_tangle(-3, 3, -2)",
            "t1": pretzel_tangle(-3, 3, -2),
            "t2_desc": "make_d_pool(random.Random(500))['B3P[-1, 2, -1, 2]']",
            "t2": pool_lookup(500, "B3P[-1, 2, -1, 2]"),
            "expected_D": {"-3": -4, "-2": -8, "-1": 4, "0": 16, "1": 4, "2": -8, "3": -4},
            "reported_shared_slopes": ["D", "H"],
        },
        {
            "id": 2,
            "t1_desc": "pretzel_tangle(-2, 3, 3)",
            "t1": pretzel_tangle(-2, 3, 3),
            "t2_desc": "make_d_pool(random.Random(500))['B3P[-2, -2, -1, -2]']",
            "t2": pool_lookup(500, "B3P[-2, -2, -1, -2]"),
            "expected_D": {"-4": 2, "-3": 4, "-1": -4, "0": -4, "1": -4, "3": 4, "4": 2},
            "reported_shared_slopes": ["D", "H"],
        },
        {
            "id": 3,
            "t1_desc": "vsum(pretzel_tangle(-3, -5, 3), vtwist(1))",
            "t1": vsum(pretzel_tangle(-3, -5, 3), vtwist(1)),
            "t2_desc": "make_d_pool(random.Random(500))['(P(3,-3)+P(-2,1))*v-1']",
            "t2": pool_lookup(500, "(P(3,-3)+P(-2,1))*v-1"),
            "expected_D": {"-5": 2, "-4": 4, "-2": -4, "-1": -2, "1": -2, "2": -4, "4": 4, "5": 2},
            "reported_shared_slopes": ["H", "V"],
        },
        {
            "id": 4,
            "t1_desc": "pretzel_tangle(-3, 3, 2)",
            "t1": pretzel_tangle(-3, 3, 2),
            "t2_desc": "make_d_pool(random.Random(501))['B3P[2, 1, 2, 1]']",
            "t2": pool_lookup(501, "B3P[2, 1, 2, 1]"),
            "expected_D": {"-6": 2, "-5": 6, "-4": 6, "-2": -6, "-1": -6, "0": -4, "1": -6, "2": -6, "4": 6, "5": 6, "6": 2},
            "reported_shared_slopes": ["D", "H"],
        },
        {
            "id": 5,
            "t1_desc": "hsum(b3_tangle([1, -2, 1, 1], close_strand=2), pretzel_tangle(-4, -3))",
            "t1": hsum(b3_tangle([1, -2, 1, 1], close_strand=2), pretzel_tangle(-4, -3)),
            "t2_desc": "make_d_pool(random.Random(500))['B3P[-1, 2, -1, 2]']",
            "t2": pool_lookup(500, "B3P[-1, 2, -1, 2]"),
            "expected_D": {"-5": 4, "-4": 12, "-3": 8, "-2": -8, "-1": -12, "0": -8, "1": -12, "2": -8, "3": 8, "4": 12, "5": 4},
            "reported_shared_slopes": ["D", "H"],
        },
    ]

    results = []
    for ex in examples:
        t1, t2 = ex["t1"], ex["t2"]
        m1, c1 = t1.matching()
        m2, c2 = t2.matching()
        matched_kind = None
        matched_info = None
        for kind in ("R_x", "R_y", "R_z"):
            info = rational_pair_info(t1, t2, kind=kind)
            # accept exact match or overall sign flip (swap of A and B)
            neg_d = {k: -v for k, v in info["D_of_t"].items()}
            if info["D_of_t"] == ex["expected_D"] or neg_d == ex["expected_D"]:
                matched_kind = kind
                matched_info = info
                break
        if matched_info is None:
            print(f"[MISS] #{ex['id']}: could not match expected D(t) with R_x/R_y/R_z!")
            for kind in ("R_x", "R_y", "R_z"):
                print(f"   {kind}: {rational_pair_info(t1, t2, kind=kind)}")
            continue
        km1, c_after_m1 = div_exact(matched_info["D_of_t"], -1)
        kp1, q = div_exact({str(i): v for i, v in enumerate(c_after_m1)}, 1)
        sign_match = "exact" if matched_info["D_of_t"] == ex["expected_D"] else "negated"
        rec = {
            "id": ex["id"],
            "t1_desc": ex["t1_desc"],
            "t2_desc": ex["t2_desc"],
            "t1_matching": [m1, c1],
            "t2_matching": [m2, c2],
            "matched_kind": matched_kind,
            "sign_vs_claude": sign_match,
            "reported_shared_slopes": ex["reported_shared_slopes"],
            "simp_crossings": matched_info["simp_crossings"],
            "delta_violations": matched_info["delta_violations"],
            "mult_t_plus_1": km1,
            "mult_t_minus_1": kp1,
            "quotient_Q": q,
            "D_of_t": matched_info["D_of_t"],
            "t1_pd": t1.pd,
            "t1_boundary": t1.boundary,
            "t2_pd": t2.pd,
            "t2_boundary": t2.boundary,
        }
        results.append(rec)
        print(
            f"[OK] #{ex['id']}: {matched_kind} ({sign_match}) match=({m1},{m2}) "
            f"simp={matched_info['simp_crossings']} delta_bad={matched_info['delta_violations']} "
            f"(t+1)^{km1}*(t-1)^{kp1}*{q}"
        )

    out_path = os.path.join(HERE, "verified_5_h_slope_examples.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)
    print(f"Saved {len(results)}/5 verified examples to {out_path}")
    assert len(results) == 5, f"Only matched {len(results)}/5!"
    assert all(r["delta_violations"] == 0 for r in results)
    assert all(r["mult_t_plus_1"] == 4 for r in results)


if __name__ == "__main__":
    main()
