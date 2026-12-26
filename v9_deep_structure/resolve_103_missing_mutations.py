"""Resolves the 103 mutant pairs (12 at <=13c + 91 at 14c) whose single-step
planar Conway cut was not found in the default diagram of name_a:
  Pass 1: Reverse direction (search diagram of name_b) with higher cycle cap (500).
  Pass 2: Forward direction on name_a with higher cycle cap (500).
  Pass 3: 2-step Conway mutation chain (name_a -> mid -> name_b) on remaining <=13c pairs
          and K14n22185 vs K14n22589.
"""
from __future__ import annotations

import json
import time
from collections import Counter
from pathlib import Path

import snappy
from spherogram import Link

from find_conway_mutations import build_dual_adjacency, test_mutation_pair

ROOT = Path(__file__).resolve().parents[1]
R13 = ROOT / "v9_deep_structure" / "results" / "conway_mutation_types.json"
R14 = ROOT / "v9_deep_structure" / "results" / "conway_mutation_types_14c.json"
OUT = ROOT / "v9_deep_structure" / "results" / "resolved_103_mutations.json"


def one_step_mutants(L: Link, max_cycles: int = 80) -> list[tuple[Link, str, str, list[int]]]:
    """Generates distinct 1-step planar Conway mutants of L."""
    faces, face_adj = build_dual_adjacency(L)
    oriented_dir: dict[tuple[int, int], int] = {}
    for comp in L.link_components:
        for cs in comp:
            oriented_dir[(cs.crossing.label, cs.strand_index)] = 1
            opp = cs.opposite()
            oriented_dir[(opp.crossing.label, opp.strand_index)] = -1

    n_f = len(faces)
    seen_cuts = set()
    muts = []
    crossings_by_lbl = {c.label: c for c in L.crossings}
    all_lbls = list(crossings_by_lbl.keys())

    cs_edge_id = {}
    next_eid = 1
    for c in L.crossings:
        for si in range(4):
            k = (c.label, si)
            opp_c, opp_i = c.adjacent[si]
            ek = tuple(sorted([k, (opp_c.label, opp_i)]))
            if ek not in cs_edge_id:
                cs_edge_id[ek] = next_eid
                next_eid += 1

    for f0 in range(n_f):
        for f1, e01 in face_adj[f0]:
            if f1 <= f0:
                continue
            for f2, e12 in face_adj[f1]:
                if f2 <= f0:
                    continue
                for f3, e23 in face_adj[f2]:
                    if f3 in (f0, f1) or f3 <= f0:
                        continue
                    for f4, e30 in face_adj[f3]:
                        if f4 != f0:
                            continue
                        raw_edges = [e01, e12, e23, e30]
                        cut_id = tuple(sorted(
                            tuple(sorted([(e[0].label, e[1]), (e[2].label, e[3])]))
                            for e in raw_edges
                        ))
                        if cut_id in seen_cuts or len(set(cut_id)) < 4:
                            continue
                        seen_cuts.add(cut_id)
                        if len(seen_cuts) > max_cycles:
                            return muts

                        removed = set()
                        for e in raw_edges:
                            removed.add((e[0].label, e[1]))
                            removed.add((e[2].label, e[3]))
                        visited = set()
                        comps = []
                        for start in all_lbls:
                            if start in visited:
                                continue
                            stack = [start]
                            comp = set()
                            while stack:
                                u = stack.pop()
                                if u in visited:
                                    continue
                                visited.add(u)
                                comp.add(u)
                                cu = crossings_by_lbl[u]
                                for si in range(4):
                                    if (u, si) in removed:
                                        continue
                                    v = cu.adjacent[si][0].label
                                    if v not in visited:
                                        stack.append(v)
                            comps.append(comp)
                        if len(comps) != 2 or min(len(comps[0]), len(comps[1])) < 2:
                            continue
                        inside = comps[0] if len(comps[0]) <= len(comps[1]) else comps[1]
                        endpoints = []
                        for e in raw_edges:
                            c1, s1, c2, s2 = e
                            if c1.label in inside and c2.label not in inside:
                                endpoints.append((c1.label, s1, c2.label, s2))
                            elif c2.label in inside and c1.label not in inside:
                                endpoints.append((c2.label, s2, c1.label, s1))
                        if len(endpoints) != 4:
                            continue
                        dirs = [oriented_dir.get((ci, si), 0) for (ci, si, _, _) in endpoints]
                        if 0 in dirs or sum(dirs) != 0:
                            continue
                        for pname, perm in (
                            ("R_z", (2, 3, 0, 1)),
                            ("R_x", (1, 0, 3, 2)),
                            ("R_y", (3, 2, 1, 0)),
                        ):
                            direct = all(dirs[k] == dirs[perm[k]] for k in range(4))
                            rev_ok = all(dirs[k] == -dirs[perm[k]] for k in range(4))
                            if not (direct or rev_ok):
                                continue
                            mtype = "POSITIVE" if direct else "NEGATIVE"
                            override = {}
                            for k in range(4):
                                ci_k, si_k, _, _ = endpoints[k]
                                _, _, co_p, so_p = endpoints[perm[k]]
                                override[(ci_k, si_k)] = next_eid + k
                                override[(co_p, so_p)] = next_eid + k
                            new_pd = []
                            for c in L.crossings:
                                quad = []
                                for si in range(4):
                                    k = (c.label, si)
                                    if k in override:
                                        quad.append(override[k])
                                    else:
                                        oc, oi = c.adjacent[si]
                                        ek = tuple(sorted([k, (oc.label, oi)]))
                                        quad.append(cs_edge_id[ek])
                                new_pd.append(quad)
                            try:
                                Lm = Link(new_pd)
                                if len(Lm.link_components) == 1:
                                    muts.append((Lm, mtype, pname, dirs))
                            except Exception:
                                continue
    return muts


def test_two_step(name_a: str, name_b: str, max_mids: int = 24) -> dict | None:
    target_M = snappy.Manifold(name_b.replace("_", ""))
    La = snappy.Link(name_a.replace("_", ""))
    mids = one_step_mutants(La, max_cycles=80)[:max_mids]
    for Lm1, t1, p1, d1 in mids:
        for Lm2, t2, p2, d2 in one_step_mutants(Lm1, max_cycles=60):
            try:
                if Lm2.exterior().is_isometric_to(target_M):
                    return {
                        "step1": {"type": t1, "perm": p1, "dirs": d1},
                        "step2": {"type": t2, "perm": p2, "dirs": d2},
                    }
            except Exception:
                continue
    return None


def main() -> None:
    t0 = time.time()
    d13 = json.loads(R13.read_text(encoding="utf-8"))
    d14 = json.loads(R14.read_text(encoding="utf-8"))
    miss13 = [r for r in d13["dg4_pos"] + d13["dg4_zero"] if not r["found"]]
    miss14 = [r for r in d14["results"] if not r["found"]]
    all_miss = [("13c", r["pair"]) for r in miss13] + [("14c", r["pair"]) for r in miss14]
    print(f"Loaded {len(miss13)} missing <=13c + {len(miss14)} missing 14c = {len(all_miss)} pairs.")

    counts = Counter()
    resolved = []
    still_missing = []

    for tag, (na, nb) in all_miss:
        # Pass 1: reverse direction (name_b -> name_a)
        rev = test_mutation_pair(nb, na, max_cycles=500)
        if rev["found"]:
            hit = rev["hit"]
            counts[f"1STEP_REV | {hit['type']} | {hit['perm']}"] += 1
            resolved.append({"tag": tag, "pair": [na, nb], "method": "1STEP_REV", "hit": hit})
            continue
        # Pass 2: forward direction with higher cap (500)
        fwd = test_mutation_pair(na, nb, max_cycles=500)
        if fwd["found"]:
            hit = fwd["hit"]
            counts[f"1STEP_FWD_500 | {hit['type']} | {hit['perm']}"] += 1
            resolved.append({"tag": tag, "pair": [na, nb], "method": "1STEP_FWD_500", "hit": hit})
            continue
        # Pass 3: 2-step chain for <=13c and K14n22185/K14n22589
        if tag == "13c" or (na == "K14n22185" and nb == "K14n22589"):
            two = test_two_step(na, nb, max_mids=30)
            if two:
                counts[f"2STEP | {two['step1']['type']}+{two['step2']['type']}"] += 1
                resolved.append({"tag": tag, "pair": [na, nb], "method": "2STEP", "hit": two})
                continue
        still_missing.append({"tag": tag, "pair": [na, nb]})
        counts["STILL_UNRESOLVED"] += 1

    print(f"\n=== RESOLUTION OF {len(all_miss)} MISSING PAIRS ({time.time() - t0:.1f}s) ===")
    print(f"  Resolved:      {len(resolved)}/{len(all_miss)}")
    print(f"  Still missing: {len(still_missing)}/{len(all_miss)}")
    for k, v in counts.most_common():
        print(f"    {k:45s} : {v}")

    if still_missing:
        print("\nSample still unresolved:")
        for x in still_missing[:15]:
            print(f"  [{x['tag']}] {x['pair'][0]} vs {x['pair'][1]}")

    OUT.write_text(json.dumps({
        "input_missing": len(all_miss),
        "resolved_count": len(resolved),
        "still_missing_count": len(still_missing),
        "counts": dict(counts.most_common()),
        "resolved": resolved,
        "still_missing": still_missing,
    }, indent=2), encoding="utf-8")
    print(f"Saved: {OUT}")


if __name__ == "__main__":
    main()
