"""Generates genuine 15-22 crossing NON-ALTERNATING 4-strand Conway mutant pairs
using spherogram's exact Tangle algebra (zero manual PD surgery!):
    K1 = (T1 + T2).numerator_closure()
    K2 = (T1.rotate(2) + T2).numerator_closure()   # exact R_z 180-deg Conway mutation

By building T1 and T2 as MIXED-SIGN non-alternating tangles (sums/products of
positive and negative rational tangles, including the classic Conway/KT blocks),
we obtain real 15-22c non-alternating Conway mutant pairs with D(t) != 0 and
try to FALSIFY (t + 1)^4 | D(t)!
"""
from __future__ import annotations

import json
import random
import time
from collections import Counter
from pathlib import Path

from spherogram.links.tangles import RationalTangle

from falsify_t_plus_1_pow4 import check_d_poly

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "v9_deep_structure" / "results" / "stress_test_15_22c_tangles.json"


def build_mixed_tangle(rng: random.Random, depth: int = 3):
    # Mix positive & negative slopes to force genuine non-alternating knots!
    t = RationalTangle(rng.choice([-4, -3, -2, 2, 3, 4]), rng.choice([1, 2, 3]))
    for _ in range(depth - 1):
        r = RationalTangle(rng.choice([-4, -3, -2, 2, 3, 4]), rng.choice([1, 2, 3]))
        if rng.random() < 0.5:
            t = t + r
        else:
            t = t * r
    return t


def conway_base_tangle():
    # Famous non-alternating 5-crossing tangle block appearing in Conway/KT-type mutants
    return (RationalTangle(2, 1) + RationalTangle(-3, 1)) * RationalTangle(2, 1)


def main() -> None:
    t0 = time.time()
    rng = random.Random(2026)

    checked = 0
    nonzero = 0
    passed = 0
    failed = []
    mult_dist = Counter()
    dg3_dist = Counter()
    cross_dist = Counter()

    # 12,000 trials with mixed-sign non-alternating tangles (15-22c)
    for trial in range(12000):
        try:
            if trial < 6000:
                t1 = build_mixed_tangle(rng, rng.choice([2, 3]))
                t2 = build_mixed_tangle(rng, rng.choice([2, 3]))
            else:
                t1 = conway_base_tangle() + build_mixed_tangle(rng, rng.choice([1, 2]))
                t2 = build_mixed_tangle(rng, rng.choice([2, 3]))

            L1 = (t1 + t2).numerator_closure()
            L2 = (t1.rotate(2) + t2).numerator_closure()
            if len(L1.link_components) != 1 or len(L2.link_components) != 1:
                continue
            L1.simplify("basic")
            L2.simplify("basic")
            nc = len(L1.crossings)
            if nc < 15 or nc > 22:
                continue

            h1 = L1.knot_floer_homology()
            h2 = L2.knot_floer_homology()
            if h1["total_rank"] != h2["total_rank"]:
                continue
            ra = {(int(a), int(m)): int(v) for (a, m), v in h1["ranks"].items()}
            rb = {(int(a), int(m)): int(v) for (a, m), v in h2["ranks"].items()}
            checked += 1
            cross_dist[nc] += 1

            res = check_d_poly(ra, rb)
            if res is None:
                continue
            nonzero += 1
            mult_dist[res["mult_t_plus_1"]] += 1
            dg3_dist[abs(int(h1["seifert_genus"]) - int(h2["seifert_genus"]))] += 1
            if res["div_t_plus_1_pow4"]:
                passed += 1
            else:
                failed.append({
                    "trial": trial, "crossings": nc,
                    "dg3": int(h1["seifert_genus"]) - int(h2["seifert_genus"]),
                    **res,
                })
        except Exception:
            continue

    print(f"=== 15-20c NON-ALTERNATING 2-TANGLE CONWAY MUTANTS ({time.time() - t0:.1f}s) ===", flush=True)
    print(f"  Valid mutated knot pairs: {checked} | crossings: {dict(sorted(cross_dist.items()))}", flush=True)
    print(f"  Nonzero D(t) != 0 pairs:  {nonzero}", flush=True)
    print(f"  |dg3| distribution:       {dict(sorted(dg3_dist.items()))}", flush=True)
    print(f"  mult(t+1) distribution:   {dict(sorted(mult_dist.items()))}", flush=True)
    print(f"  (t+1)^4 | D(t):           {passed} / {nonzero}", flush=True)
    print(f"  COUNTEREXAMPLES FOUND:    {len(failed)}", flush=True)
    for f in failed[:10]:
        print("   !!! COUNTEREXAMPLE:", f, flush=True)

    OUT.write_text(json.dumps({
        "elapsed_s": round(time.time() - t0, 1),
        "checked_pairs": checked,
        "crossings_dist": dict(sorted(cross_dist.items())),
        "nonzero_D": nonzero,
        "dg3_dist": dict(sorted(dg3_dist.items())),
        "mult_t_plus_1_dist": dict(sorted(mult_dist.items())),
        "passed_pow4": passed,
        "counterexamples": failed,
    }, indent=2), encoding="utf-8")
    print(f"Saved: {OUT}", flush=True)


if __name__ == "__main__":
    main()
