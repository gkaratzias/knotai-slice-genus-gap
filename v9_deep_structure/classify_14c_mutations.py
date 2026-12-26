"""Runs the exact planar Conway mutation finder & orientation classifier
(imported from find_conway_mutations.py) on ALL 436 verified 14-crossing
dg3 > 0 mutant pairs in census_14c_verified_mutants.json.
"""
from __future__ import annotations

import json
import time
from collections import Counter
from pathlib import Path

from find_conway_mutations import test_mutation_pair

ROOT = Path(__file__).resolve().parents[1]
CENSUS = ROOT / "v8_livingston_hunt" / "results" / "census_14c_verified_mutants.json"
OUT = ROOT / "v9_deep_structure" / "results" / "conway_mutation_types_14c.json"


def main() -> None:
    t0 = time.time()
    d = json.loads(CENSUS.read_text(encoding="utf-8"))
    pairs = d["dg3_pos_pairs"]
    print(f"Classifying planar Conway mutations on {len(pairs)} verified 14c dg3 > 0 pairs...")

    counts = Counter()
    results = []
    for i, p in enumerate(pairs):
        res = test_mutation_pair(p["hi"], p["lo"], max_cycles=120)
        res["da0"] = p["da0"]
        res["dm0"] = p["dm0"]
        res["dg3"] = p["dg3"]
        res["det"] = p["det"]
        if res["found"]:
            counts[(res["hit"]["type"], res["hit"]["perm"])] += 1
        else:
            counts[("NOT_FOUND_IN_DIAG", "-")] += 1
        results.append(res)
        if (i + 1) % 100 == 0:
            print(f"  {i + 1}/{len(pairs)} done ({time.time() - t0:.1f}s)...")

    found_n = sum(1 for r in results if r["found"])
    print(f"\n=== 14c CONWAY MUTATION TYPES (n={len(pairs)}, found={found_n}/{len(pairs)}, {time.time() - t0:.1f}s) ===")
    for k, v in counts.most_common():
        print(f"  {k[0]:18s} | {k[1]:22s} : {v}")

    OUT.write_text(json.dumps({
        "n_pairs": len(pairs),
        "found_count": found_n,
        "elapsed_s": round(time.time() - t0, 1),
        "counts": {f"{k[0]} | {k[1]}": v for k, v in counts.most_common()},
        "results": results,
    }, indent=2), encoding="utf-8")
    print(f"Saved: {OUT}")


if __name__ == "__main__":
    main()
