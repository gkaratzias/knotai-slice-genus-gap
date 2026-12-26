"""Deep backtrack pass (60 tries x 2 directions = up to 120 randomized diagrams per pair)
to hunt hidden 1-step planar Conway mutations in the last 41 / 542 unresolved pairs.
"""
from __future__ import annotations

import json
import time
from collections import Counter
from pathlib import Path

import snappy
from spherogram import Link

from resolve_103_missing_mutations import one_step_mutants

ROOT = Path(__file__).resolve().parents[1]
PREV = ROOT / "v9_deep_structure" / "results" / "resolved_final_68.json"
OUT = ROOT / "v9_deep_structure" / "results" / "resolved_final_41.json"


def backtrack_deep(name_a: str, name_b: str, tries: int = 60) -> dict | None:
    target_M = snappy.Manifold(name_b.replace("_", ""))
    for t_i in range(tries):
        L = snappy.Link(name_a.replace("_", ""))
        try:
            L.backtrack(steps=4 + (t_i % 8) * 2)
            L.simplify("basic")
            L = Link(L.PD_code())
        except Exception:
            continue
        for Lm, mtype, pname, dirs in one_step_mutants(L, max_cycles=150):
            try:
                if Lm.exterior().is_isometric_to(target_M):
                    return {"try": t_i, "type": mtype, "perm": pname, "dirs": dirs}
            except Exception:
                continue
    return None


def main() -> None:
    t0 = time.time()
    prev = json.loads(PREV.read_text(encoding="utf-8"))
    items = prev["still_unresolved"]
    print(f"Deep backtrack on final {len(items)} unresolved pairs (60 tries x 2 dirs)...")

    resolved = []
    still = []
    counts = Counter()

    for i, item in enumerate(items):
        tag = item["tag"]
        na, nb = item["pair"]
        bt = backtrack_deep(na, nb, tries=60)
        direction = "fwd"
        if not bt:
            bt = backtrack_deep(nb, na, tries=60)
            direction = "rev"
        if bt:
            resolved.append({"tag": tag, "pair": [na, nb], "method": f"1STEP_BT60_{direction}", "hit": bt})
            counts[f"1STEP_BT60_{direction} | {bt['type']}"] += 1
        else:
            still.append({"tag": tag, "pair": [na, nb]})
            counts["STILL_UNRESOLVED"] += 1

        if (i + 1) % 10 == 0:
            print(
                f"  {i + 1}/{len(items)} done | resolved={len(resolved)} "
                f"| unres={len(still)} ({time.time() - t0:.1f}s)"
            )

    print(f"\n=== FINAL 41 DEEP BACKTRACK ({time.time() - t0:.1f}s) ===")
    print(f"  Resolved:         {len(resolved)}/{len(items)}")
    print(f"  Still unresolved: {len(still)}/{len(items)}")
    for k, v in counts.most_common():
        print(f"    {k:40s} : {v}")

    if still:
        print("\nRemaining unresolved pairs:")
        for x in still:
            print(f"  [{x['tag']}] {x['pair'][0]} vs {x['pair'][1]}")

    OUT.write_text(json.dumps({
        "input_count": len(items),
        "elapsed_s": round(time.time() - t0, 1),
        "resolved_count": len(resolved),
        "still_unresolved_count": len(still),
        "counts": dict(counts.most_common()),
        "resolved": resolved,
        "still_unresolved": still,
    }, indent=2), encoding="utf-8")
    print(f"Saved: {OUT}")


if __name__ == "__main__":
    main()
