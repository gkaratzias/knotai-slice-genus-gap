"""Finds exact planar Conway mutations (4-face cycles in the dual graph of a knot
diagram) connecting pairs of mutant knots, and classifies each discovered mutation
as POSITIVE (direct orientation match) or NEGATIVE (requires reversing the inside
tangle orientation).

Tests first on Conway (11n_34) vs Kinoshita-Terasaka (11n_42), then on all 19
(dg3 > 0, dg4 > 0) <=13c pairs and K14n22185 vs K14n22589.
"""
from __future__ import annotations

import json
from collections import defaultdict
from pathlib import Path

import snappy
from spherogram import Link

ROOT = Path(__file__).resolve().parents[1]
CORR = ROOT / "v7_open_problems" / "results" / "mutant_hfk_law_corrected.json"
OUT = ROOT / "v9_deep_structure" / "results" / "conway_mutation_types.json"


def build_dual_adjacency(L: Link):
    """Returns (faces, edge_list, face_adj) for the planar diagram of L."""
    faces = L.faces()
    # Map each oriented edge (crossing.label, strand_idx) -> face index
    cs_to_face: dict[tuple[int, int], int] = {}
    for fi, face in enumerate(faces):
        for cs in face:
            cs_to_face[(cs.crossing.label, cs.strand_index)] = fi

    # Each PD edge connects two oriented crossing-strands (c1, i1) and (c2, i2).
    # In the dual graph, it separates the face on its left from the face on its right.
    seen_edges = set()
    face_adj = defaultdict(list)  # fi -> list of (fj, edge_tuple)
    for c in L.crossings:
        for i in range(4):
            key = (c.label, i)
            opp_c, opp_i = c.adjacent[i]
            opp_key = (opp_c.label, opp_i)
            ekey = tuple(sorted([key, opp_key]))
            if ekey in seen_edges:
                continue
            seen_edges.add(ekey)
            # Face indices touching the two sides of this edge
            f1 = cs_to_face.get(key)
            f2 = cs_to_face.get(opp_key)
            if f1 is not None and f2 is not None and f1 != f2:
                face_adj[f1].append((f2, (c, i, opp_c, opp_i)))
                face_adj[f2].append((f1, (opp_c, opp_i, c, i)))
    return faces, face_adj


def test_mutation_pair(name_a: str, name_b: str, max_cycles: int = 80) -> dict:
    """Finds planar 4-edge cuts of name_a whose Klein-4 mutations yield name_b."""
    L = snappy.Link(name_a.replace("_", ""))
    target_M = snappy.Manifold(name_b.replace("_", ""))
    pd = L.PD_code()
    n_c = len(pd)

    # Map each PD edge label -> list of (crossing_idx, pos_in_4tuple)
    edge_pos = defaultdict(list)
    for ci, quad in enumerate(pd):
        for pi, el in enumerate(quad):
            edge_pos[el].append((ci, pi))

    # Build oriented direction of each edge along the knot traversal:
    # In PD code, (a, b, c, d): strand 1 goes a -> c, strand 2 goes b -> d (or reverse).
    # For a clean orientation map, use L.orient() or strand traversal on Crossing objects.
    faces, face_adj = build_dual_adjacency(L)

    # Map (c.label, i) -> pd edge label
    # Actually spherogram's Crossing.directions or Link._build_components gives exact orientation!
    oriented_dir: dict[tuple[int, int], int] = {}
    for comp in L.link_components:
        for cs in comp:
            # cs is the strand ENTERING cs.crossing at cs.strand_index
            oriented_dir[(cs.crossing.label, cs.strand_index)] = 1
            opp = cs.opposite()
            oriented_dir[(opp.crossing.label, opp.strand_index)] = -1

    # Enumerate distinct simple 4-cycles in the dual graph
    n_f = len(faces)
    seen_cuts = set()
    hits = []

    # Build crossing adjacency map via PD code for quick bipartition
    c_adj = defaultdict(list)
    for el, locs in edge_pos.items():
        if len(locs) == 2:
            (c1, _), (c2, _) = locs
            c_adj[c1].append((c2, el))
            c_adj[c2].append((c1, el))

    for f0 in range(n_f):
        for f1, e01 in face_adj[f0]:
            if f1 <= f0:
                continue
            for f2, e12 in face_adj[f1]:
                if f2 == f0 or f2 <= f0:
                    continue
                for f3, e23 in face_adj[f2]:
                    if f3 in (f0, f1) or f3 <= f0:
                        continue
                    for f4, e30 in face_adj[f3]:
                        if f4 != f0:
                            continue
                        # Found 4-cycle f0-f1-f2-f3-f0
                        raw_edges = [e01, e12, e23, e30]
                        cut_id = tuple(sorted(
                            tuple(sorted([(e[0].label, e[1]), (e[2].label, e[3])]))
                            for e in raw_edges
                        ))
                        if cut_id in seen_cuts or len(set(cut_id)) < 4:
                            continue
                        seen_cuts.add(cut_id)
                        if len(seen_cuts) > max_cycles:
                            break

                        # Convert cut edges to PD edge labels via CrossingStrand.label?
                        # Instead, build the 2-component graph split by removing these 4 crossing-edges
                        removed_pairs = set()
                        for e in raw_edges:
                            removed_pairs.add((e[0].label, e[1]))
                            removed_pairs.add((e[2].label, e[3]))

                        # Find connected components of crossings avoiding removed_pairs
                        crossings_by_lbl = {c.label: c for c in L.crossings}
                        all_lbls = list(crossings_by_lbl.keys())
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
                                    if (u, si) in removed_pairs:
                                        continue
                                    v = cu.adjacent[si][0].label
                                    if v not in visited:
                                        stack.append(v)
                            comps.append(comp)
                        if len(comps) != 2:
                            continue
                        if min(len(comps[0]), len(comps[1])) < 2:
                            continue

                        # Pick smaller side as "inside" tangle
                        inside = comps[0] if len(comps[0]) <= len(comps[1]) else comps[1]

                        # Determine oriented endpoint (c_in, s_in, c_out, s_out) for each of the 4 cut edges in cyclic order
                        endpoints = []
                        for e in raw_edges:
                            c1, s1, c2, s2 = e
                            if c1.label in inside and c2.label not in inside:
                                endpoints.append((c1.label, s1, c2.label, s2))
                            elif c2.label in inside and c1.label not in inside:
                                endpoints.append((c2.label, s2, c1.label, s1))
                        if len(endpoints) != 4:
                            continue

                        # Check strand direction entering (+) or leaving (-) the inside tangle
                        # Comp traversal sets oriented_dir[(c, s)]
                        dirs = [oriented_dir.get((ci, si), 0) for (ci, si, _, _) in endpoints]
                        if 0 in dirs or sum(dirs) != 0:
                            continue

                        # Apply the 3 nontrivial Klein-4 permutations on the 4 boundary endpoints:
                        perms = [
                            ("R_z (180° in-plane)", (2, 3, 0, 1)),
                            ("R_x (flip horiz)", (1, 0, 3, 2)),
                            ("R_y (flip vert)", (3, 2, 1, 0)),
                        ]
                        # Build fresh integer PD code with unique edge ids from crossing-strand pairs
                        cs_edge_id = {}
                        next_eid = 1
                        for c in L.crossings:
                            for si in range(4):
                                k = (c.label, si)
                                opp_c, opp_i = c.adjacent[si]
                                ok = (opp_c.label, opp_i)
                                ekey = tuple(sorted([k, ok]))
                                if ekey not in cs_edge_id:
                                    cs_edge_id[ekey] = next_eid
                                    next_eid += 1

                        base_eids = {}
                        for ci, si, co, so in endpoints:
                            ek = tuple(sorted([(ci, si), (co, so)]))
                            base_eids[(ci, si)] = cs_edge_id[ek]

                        # For each permutation, reconnect inside endpoint k to outside endpoint perm[k]
                        for pname, perm in perms:
                            # Direct orientation match?
                            # Edge k enters inside with dir dirs[k]; outside receives -dirs[k]
                            # Gluing inside[k] to outside[perm[k]] matches orientation directly iff dirs[k] == dirs[perm[k]]
                            direct = all(dirs[k] == dirs[perm[k]] for k in range(4))
                            reversed_ok = all(dirs[k] == -dirs[perm[k]] for k in range(4))
                            if direct:
                                mut_type = "POSITIVE"
                            elif reversed_ok:
                                mut_type = "NEGATIVE"
                            else:
                                mut_type = "UNORIENTABLE"

                            # Construct new PD code
                            override_map = {}
                            for k in range(4):
                                ci_k, si_k, _, _ = endpoints[k]
                                _, _, co_p, so_p = endpoints[perm[k]]
                                override_map[(ci_k, si_k)] = next_eid + k
                                override_map[(co_p, so_p)] = next_eid + k

                            new_pd = []
                            for c in L.crossings:
                                quad = []
                                for si in range(4):
                                    k = (c.label, si)
                                    if k in override_map:
                                        quad.append(override_map[k])
                                    else:
                                        opp_c, opp_i = c.adjacent[si]
                                        ek = tuple(sorted([k, (opp_c.label, opp_i)]))
                                        quad.append(cs_edge_id[ek])
                                new_pd.append(quad)

                            try:
                                Lm = Link(new_pd)
                                if len(Lm.link_components) != 1:
                                    continue
                                Mm = Lm.exterior()
                                if Mm.is_isometric_to(target_M):
                                    hits.append({
                                        "perm": pname,
                                        "type": mut_type,
                                        "dirs": dirs,
                                        "inside_size": len(inside),
                                    })
                                    return {"pair": [name_a, name_b], "found": True, "cuts_checked": len(seen_cuts), "hit": hits[0]}
                            except Exception:
                                continue

    return {"pair": [name_a, name_b], "found": False, "cuts_checked": len(seen_cuts)}


def run_batch(label: str, pairs: list[dict]) -> list[dict]:
    results = []
    counts = defaultdict(int)
    for p in pairs:
        res = test_mutation_pair(p["hi"], p["lo"], max_cycles=150)
        res["da0"] = p["da0"]
        res["dm0"] = p["dm0"]
        res["dg3"] = p["dg3"]
        res["dg4"] = p["dg4"]
        if res["found"]:
            mtype = res["hit"]["type"]
            perm = res["hit"]["perm"]
            counts[(mtype, perm)] += 1
        else:
            counts[("NOT_FOUND_IN_DIAG", "-")] += 1
        results.append(res)
    found_n = sum(1 for r in results if r["found"])
    print(f"\n=== {label} (n={len(pairs)}, found={found_n}/{len(pairs)}) ===")
    for k, v in sorted(counts.items(), key=lambda x: -x[1]):
        print(f"  {k[0]:18s} | {k[1]:22s} : {v}")
    return results


def main() -> None:
    d = json.loads(CORR.read_text(encoding="utf-8"))
    pos_res = run_batch("dg3 > 0, dg4 > 0 (Conway/KT type)", d["dg4_pos_pairs"])
    zero_res = run_batch("dg3 > 0, dg4 == 0", d["dg4_zero_pairs"])

    print("\n--- All 19 (dg3>0, dg4>0) pairs ---")
    for r in pos_res:
        na, nb = r["pair"]
        if r["found"]:
            h = r["hit"]
            print(f"  {na:10s} vs {nb:10s} | {h['type']:10s} | {h['perm']:20s} | dirs={h['dirs']} | in={h['inside_size']}")
        else:
            print(f"  {na:10s} vs {nb:10s} | NOT_FOUND  | cuts={r['cuts_checked']}")

    OUT.write_text(json.dumps({
        "note": (
            "POSITIVE = direct orientation match (dirs[k] == dirs[perm[k]]) without reversing the inside tangle; "
            "NEGATIVE = dirs[k] == -dirs[perm[k]], requiring orientation reversal of the inside tangle."
        ),
        "dg4_pos": pos_res,
        "dg4_zero": zero_res,
    }, indent=2), encoding="utf-8")
    print(f"\nSaved: {OUT}")


if __name__ == "__main__":
    main()
