"""Analyze results_H_probes.json carefully!

Check:
1. Exact counts for Step 1, Step 2, Step 3 by probe.
2. Which hits are PURE-H (only H-class parallel slopes) vs mixed (D+H or V+H).
3. Check the full delta-slice breakdown, Q(t), and verify for Step 1's smallest hit
   (rot90(B3[2,-1,-1,2,2,1,-2]) x P(2,-3)) what slopes are parallel and whether
   it is a genuine C(1) Case II hit at slope 0/1!
4. Remember the key mathematical question:
   In N(H_probe + P(2,-3)), match(H_probe) = H, match(P(2,-3)) = V, so v_w = D.
   Thus slope 0/1 (class H) has v_s = H != v_w = D!
   If P(2,-3) has ONLY i_1(0/1) (weight 2 total) and NO i_2(0/1), HOW did
   rot90(B3[2,-1,-1,2,2,1,-2]) x P(2,-3) give D != 0?!
"""
from __future__ import annotations

import collections
import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
CASE3B = ROOT / "v9_deep_structure" / "case3b_round2"
sys.path.insert(0, str(CASE3B))
sys.path.insert(0, str(ROOT / "v9_deep_structure" / "lemma_d_hunt"))

from fix_slopes import cls, neg
from hunt_lemma_d import TanglePD, numerator_glue, pretzel_tangle
from slopes import measure


def parallel_classes(s1: dict, s2: dict) -> tuple[list[str], list[str]]:
    par_slopes = sorted([s for s in s1 if neg(s) in s2])
    par_cls = sorted({cls(s) for s in par_slopes})
    return par_slopes, par_cls


def main():
    data = json.load(open(HERE / "results_H_probes.json"))
    probes = {p["name"]: p["slopes"] for p in json.load(open(HERE / "probes.json"))["h_probes"]}

    print("=== ACTIVE PROBES ===")
    for p in data["active_probes"]:
        print(f"  {p['name']:36s} slopes={p['slopes']}  asym_vs_P2m3={p['asym_vs_P2m3']}")

    for step_name in ("step1", "step2", "step3"):
        step = data[step_name]
        print(f"\n=== {step_name.upper()} ===")
        print("Counts:", step["counts"])
        hits = step["hits"]
        print(f"Total hits: {len(hits)}")

        by_probe = collections.Counter(h["probe"] for h in hits)
        print("Hits by probe:", dict(by_probe))

        by_mult = collections.Counter(h["total_mult"] for h in hits)
        print("Hits by total_mult:", dict(by_mult))

        by_iso = collections.Counter(h["iso"] for h in hits)
        print("Hits by iso:", dict(by_iso))

        delta_bad_hits = [h for h in hits if h["delta_bad"]]
        print(f"delta_bad hits (any slice mult < 4): {len(delta_bad_hits)}")

        # Parallel classes for every hit
        pc_counts = collections.Counter()
        pure_h_hits = []
        for h in hits:
            psl = probes[h["probe"]]
            tsl = h["target_slopes"]
            ps, pc = parallel_classes(psl, tsl)
            pc_counts["+".join(pc) or "NONE"] += 1
            if pc == ["H"]:
                pure_h_hits.append((ps, h))
        print("Parallel classes across hits:", dict(pc_counts))
        print(f"PURE-H hits (ONLY H-class parallel slopes!): {len(pure_h_hits)}")

        # Breakdown of pure-H hits by probe and total_mult
        ph_by_probe = collections.Counter(h["probe"] for _, h in pure_h_hits)
        ph_by_mult = collections.Counter(h["total_mult"] for _, h in pure_h_hits)
        ph_by_slopes = collections.Counter(tuple(ps) for ps, _ in pure_h_hits)
        print("  Pure-H by probe:", dict(ph_by_probe))
        print("  Pure-H by mult:", dict(ph_by_mult))
        print("  Pure-H by parallel slopes:", dict(ph_by_slopes))

        # Show 5 representative pure-H hits
        seen_t = set()
        shown = 0
        for ps, h in pure_h_hits:
            key = (h["probe"], h["target"], h["mutation"])
            if key in seen_t:
                continue
            seen_t.add(key)
            slice_mults = {d: s["mult"] for d, s in h["per_slice"].items()}
            print(f"  EX: {h['probe']} x {h['target']} ({h['mutation']}) par={ps} "
                  f"mult={h['total_mult']} slices={slice_mults} delta_bad={h['delta_bad']} "
                  f"iso={h['iso']} Q={h['total_Q']}")
            shown += 1
            if shown >= 6:
                break

    # Extra check: what are the exact slopes of P(2,-3), P(2,-5), P(4,-3)?
    print("\n=== EXACT SLOPES OF REFERENCE V-TANGLES ===")
    for nm, T in [("P(2,-3)", pretzel_tangle(2, -3)), ("P(2,-5)", pretzel_tangle(2, -5)), ("P(4,-3)", pretzel_tangle(4, -3))]:
        sl, res, nd, rk, nc = measure(T, cand_max=3, data_max=6)
        print(f"  {nm}: matching={T.matching()} slopes={sl} res={res:.2g}")

    # Check if P(2,-3) x rot90(B3[2,-1,-1,2,2,1,-2]) has mult=4 and show its per-slice Q!
    print("\n=== DETAILED SLICE CHECK: STEP 1 SMALLEST HIT ===")
    for h in data["step1"]["hits"][:3]:
        print(f"  {h['probe']} x {h['target']} ({h['mutation']}):")
        print(f"    total_mult={h['total_mult']} total_Q={h['total_Q']} total_D={h['total_D']} iso={h['iso']}")
        for d, s in sorted(h["per_slice"].items(), key=lambda kv: int(kv[0])):
            print(f"    delta={d}: mult={s['mult']} Q={s['Q']} D={s['D']}")


if __name__ == "__main__":
    main()
