"""Final mutation-resolution pass for the remaining 99 pairs (8 <=13c + 91 14c):
  - For all 91 14c pairs: 2-step Conway mutation chain (cached per unique name_a).
  - For the 8 <=13c pairs (13n_3870-13n_3941 family) + K14n22185 vs K14n22589:
    deeper 2-step (max_mids=80) + randomized backtrack diagrams (15 tries) checking
    1-step planar Conway cuts (detects Conway spheres hidden in the default diagram).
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
PREV = ROOT / "v9_deep_structure" / "results" / "resolved_103_mutations.json"
OUT = ROOT / "v9_deep_structure" / "results" / "bfs_final_99.json"


def try_backtrack_one_step(name_a: str, name_b: str, tries: int = 15) -> dict | None:
    target_M = snappy.Manifold(name_b.replace("_", ""))
    for t_i in range(tries):
        L = snappy.Link(name_a.replace("_", ""))
        try:
            L.backtrack(steps=6 + (t_i % 5) * 2)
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


def main() -> None:
    t0 = time.time()
    prev = json.loads(PREV.read_text(encoding="utf-8"))
    still = prev["still_missing"]
    print(f"Loaded {len(still)} still-unresolved pairs.")

    # Cache 1-step & 2-step exterior lists per unique name_a? Even faster: cache 1-step mutants per name_a
    # (unique by isometric exterior? Too slow to dedup all; dedup by PD tuple!)
    one_step_cache: dict[str, list] = {}
    two_step_resolved = []
    backtrack_resolved = []
    unresolved = []
    counts = Counter()

    def get_mids(nm: str, cap: int = 36) -> list:
        key = f"{nm}:{cap}"
        if key not in one_step_cache:
            L = snappy.Link(nm.replace("_", ""))
            seen_pd = set()
            mids = []
            for Lm, t1, p1, d1 in one_step_mutants(L, max_cycles=100):
                pd_k = tuple(tuple(q) for q in Lm.PD_code())
                if pd_k in seen_pd:
                    continue
                seen_pd.add(pd_k)
                mids.append((Lm, t1, p1, d1))
                if len(mids) >= cap:
                    break
            one_step_cache[key] = mids
        return one_step_cache[key]

    for i, item in enumerate(still):
        tag = item["tag"]
        na, nb = item["pair"]
        target_M = snappy.Manifold(nb.replace("_", ""))

        # 1. Deeper 2-step check
        cap = 70 if (tag == "13c" or na == "K14n22185") else 22
        found = None
        for Lm1, t1, p1, d1 in get_mids(na, cap=cap):
            for Lm2, t2, p2, d2 in one_step_mutants(Lm1, max_cycles=60):
                try:
                    if Lm2.exterior().is_isometric_to(target_M):
                        found = {
                            "step1": {"type": t1, "perm": p1, "dirs": d1},
                            "step2": {"type": t2, "perm": p2, "dirs": d2},
                        }
                        break
                except Exception:
                    continue
            if found:
                break

        if found:
            two_step_resolved.append({"tag": tag, "pair": [na, nb], "method": "2STEP", "hit": found})
            counts[f"2STEP | {found['step1']['type']}+{found['step2']['type']}"] += 1
            continue

        # 2. For <=13c and K14n22185/K14n22589: try randomized backtrack diagrams (1-step Conway cut)
        if tag == "13c" or na == "K14n22185":
            bt = try_backtrack_one_step(na, nb, tries=15)
            if not bt:
                bt = try_backtrack_one_step(nb, na, tries=15)
            if bt:
                backtrack_resolved.append({"tag": tag, "pair": [na, nb], "method": "1STEP_BACKTRACK", "hit": bt})
                counts[f"1STEP_BACKTRACK | {bt['type']} | {bt['perm']}"] += 1
                continue

        unresolved.append({"tag": tag, "pair": [na, nb]})
        counts["STILL_UNRESOLVED"] += 1

        if (i + 1) % 25 == 0:
            print(
                f"  {i + 1}/{len(still)} done | 2step={len(two_step_resolved)} "
                f"| bt={len(backtrack_resolved)} | unres={len(unresolved)} ({time.time() - t0:.1f}s)"
            )

    print(f"\n=== FINAL PASS ON {len(still)} REMAINING PAIRS ({time.time() - t0:.1f}s) ===")
    print(f"  2-step resolved:    {len(two_step_resolved)}")
    print(f"  Backtrack resolved: {len(backtrack_resolved)}")
    print(f"  Still unresolved:   {len(unresolved)}")
    for k, v in counts.most_common():
        print(f"    {k:45s} : {v}")

    OUT.write_text(json.dumps({
        "input_count": len(still),
        "elapsed_s": round(time.time() - t0, 1),
        "two_step_resolved_count": len(two_step_resolved),
        "backtrack_resolved_count": len(backtrack_resolved),
        "still_unresolved_count": len(unresolved),
        "counts": dict(counts.most_common()),
        "two_step_resolved": two_step_resolved,
        "backtrack_resolved": backtrack_resolved,
        "still_unresolved": unresolved,
    }, indent=2), encoding="utf-8")
    print(f"Saved: {OUT}")


if __name__ == "__main__":
    main()
