"""Final push on the last 68 / 542 unresolved dg3 > 0 mutant pairs:
  Pass 1: 1-step planar Conway mutation after randomized backtrack moves (both directions).
  Pass 2: Bounded depth-3 BFS (3-step Conway mutation chain) for remaining pairs.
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
PREV = ROOT / "v9_deep_structure" / "results" / "bfs_final_99.json"
OUT = ROOT / "v9_deep_structure" / "results" / "resolved_final_68.json"


def backtrack_one_step(name_a: str, name_b: str, tries: int = 20) -> dict | None:
    target_M = snappy.Manifold(name_b.replace("_", ""))
    for t_i in range(tries):
        L = snappy.Link(name_a.replace("_", ""))
        try:
            L.backtrack(steps=6 + (t_i % 6) * 2)
            L.simplify("basic")
            L = Link(L.PD_code())
        except Exception:
            continue
        for Lm, mtype, pname, dirs in one_step_mutants(L, max_cycles=120):
            try:
                if Lm.exterior().is_isometric_to(target_M):
                    return {"try": t_i, "type": mtype, "perm": pname, "dirs": dirs}
            except Exception:
                continue
    return None


def three_step_bfs(name_a: str, name_b: str, w1: int = 10, w2: int = 6) -> dict | None:
    target_M = snappy.Manifold(name_b.replace("_", ""))
    seen_pd = set()

    def unique_muts(L: Link, cap: int, max_cyc: int = 60) -> list:
        out = []
        for Lm, t, p, d in one_step_mutants(L, max_cycles=max_cyc):
            pk = tuple(tuple(q) for q in Lm.PD_code())
            if pk in seen_pd:
                continue
            seen_pd.add(pk)
            out.append((Lm, t, p, d))
            if len(out) >= cap:
                break
        return out

    La = snappy.Link(name_a.replace("_", ""))
    seen_pd.add(tuple(tuple(q) for q in La.PD_code()))
    level1 = unique_muts(La, w1, max_cyc=80)
    for Lm1, t1, p1, _ in level1:
        level2 = unique_muts(Lm1, w2, max_cyc=50)
        for Lm2, t2, p2, _ in level2:
            for Lm3, t3, p3, _ in one_step_mutants(Lm2, max_cycles=40):
                try:
                    if Lm3.exterior().is_isometric_to(target_M):
                        return {
                            "chain": f"{t1}+{t2}+{t3}",
                            "perms": [p1, p2, p3],
                        }
                except Exception:
                    continue
    return None


def main() -> None:
    t0 = time.time()
    prev = json.loads(PREV.read_text(encoding="utf-8"))
    items = prev["still_unresolved"]
    print(f"Loaded {len(items)} final unresolved pairs.")

    bt_res = []
    bfs3_res = []
    still = []
    counts = Counter()

    for i, item in enumerate(items):
        tag = item["tag"]
        na, nb = item["pair"]

        # Pass 1: randomized backtrack (both directions)
        bt = backtrack_one_step(na, nb, tries=18)
        direction = "fwd"
        if not bt:
            bt = backtrack_one_step(nb, na, tries=18)
            direction = "rev"
        if bt:
            bt_res.append({"tag": tag, "pair": [na, nb], "method": f"1STEP_BT_{direction}", "hit": bt})
            counts[f"1STEP_BT_{direction} | {bt['type']}"] += 1
            continue

        # Pass 2: bounded 3-step BFS
        b3 = three_step_bfs(na, nb, w1=10, w2=6)
        if b3:
            bfs3_res.append({"tag": tag, "pair": [na, nb], "method": "3STEP_BFS", "hit": b3})
            counts[f"3STEP | {b3['chain']}"] += 1
            continue

        still.append({"tag": tag, "pair": [na, nb]})
        counts["STILL_UNRESOLVED"] += 1

        if (i + 1) % 15 == 0:
            print(
                f"  {i + 1}/{len(items)} done | bt={len(bt_res)} | bfs3={len(bfs3_res)} "
                f"| unres={len(still)} ({time.time() - t0:.1f}s)"
            )

    print(f"\n=== FINAL 68 RESOLUTION ({time.time() - t0:.1f}s) ===")
    print(f"  Backtrack 1-step resolved: {len(bt_res)}")
    print(f"  3-step BFS resolved:       {len(bfs3_res)}")
    print(f"  Still unresolved:          {len(still)}")
    for k, v in counts.most_common():
        print(f"    {k:45s} : {v}")

    OUT.write_text(json.dumps({
        "input_count": len(items),
        "elapsed_s": round(time.time() - t0, 1),
        "backtrack_resolved_count": len(bt_res),
        "bfs3_resolved_count": len(bfs3_res),
        "still_unresolved_count": len(still),
        "counts": dict(counts.most_common()),
        "backtrack_resolved": bt_res,
        "bfs3_resolved": bfs3_res,
        "still_unresolved": still,
    }, indent=2), encoding="utf-8")
    print(f"Saved: {OUT}")


if __name__ == "__main__":
    main()
