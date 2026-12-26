"""End-to-end audit verifying 542 / 542 (100.0%) resolution across <=14c:
  - Cross-checks every pair ID from mutant_hfk_law_corrected.json (106 <=13c)
    and census_14c_verified_mutants.json (436 14c) against the resolution JSONs
    to prove 0 missing and 0 unverified pairs.
  - Independently reconstructs the 6-strand Flip_1 mutation from K14n22589 -> K14n22185
    and verifies BOTH Manifold.is_isometric_to() AND exact bigraded knot_floer_homology()!
"""
from __future__ import annotations

import json
from pathlib import Path

import snappy
from spherogram import Link

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "v9_deep_structure" / "results"


def verify_ruberman_pair() -> dict:
    L = snappy.Link("K14n22589")
    target_M = snappy.Manifold("K14n22185")
    target_hfk = snappy.Link("K14n22185").knot_floer_homology()

    crossings = list(L.crossings)
    n = len(crossings)
    lbl_to_idx = {c.label: idx for idx, c in enumerate(crossings)}
    adj = [[(0, 0)] * 4 for _ in range(n)]
    nbr_mask = [0] * n
    for idx, c in enumerate(crossings):
        m = 0
        for si in range(4):
            oc, oi = c.adjacent[si]
            v = lbl_to_idx[oc.label]
            adj[idx][si] = (v, oi)
            m |= (1 << v)
        nbr_mask[idx] = m

    cs_edge_id = {}
    next_eid = 1
    for c in crossings:
        for si in range(4):
            k = (c.label, si)
            oc, oi = c.adjacent[si]
            ek = tuple(sorted([k, (oc.label, oi)]))
            if ek not in cs_edge_id:
                cs_edge_id[ek] = next_eid
                next_eid += 1

    oriented_dir = {}
    for comp in L.link_components:
        for cs in comp:
            oriented_dir[(cs.crossing.label, cs.strand_index)] = 1
            opp = cs.opposite()
            oriented_dir[(opp.crossing.label, opp.strand_index)] = -1

    perm = (1, 0, 5, 4, 3, 2)  # Flip_1
    for mask in range(3, (1 << n) - 1):
        if mask.bit_count() != 10:
            continue
        cut_he = []
        for u in range(n):
            if not (mask & (1 << u)):
                continue
            for si in range(4):
                v, sj = adj[u][si]
                if not (mask & (1 << v)):
                    cut_he.append((u, si, v, sj))
        if len(cut_he) != 6:
            continue
        lsb = mask & -mask
        vis, fr = lsb, lsb
        while fr:
            b = fr & -fr
            u = b.bit_length() - 1
            fr ^= b
            nn = (nbr_mask[u] & mask) & ~vis
            vis |= nn
            fr |= nn
        if vis != mask:
            continue

        cut_set = {(u, si): (u, si, v, sj) for (u, si, v, sj) in cut_he}
        start = (cut_he[0][0], cut_he[0][1])
        order, cur, steps, valid = [], start, 0, False
        while steps < 4 * n + 12:
            if cur in cut_set:
                order.append(cut_set[cur])
                cur = (cur[0], (cur[1] + 1) % 4)
            else:
                v, sj = adj[cur[0]][cur[1]]
                cur = (v, (sj + 1) % 4)
            steps += 1
            if cur == start and order:
                valid = (len(order) == 6)
                break
        if not valid or len({(x[0], x[1]) for x in order}) != 6:
            continue

        inside_lbls = {crossings[u].label for u in range(n) if (mask & (1 << u))}
        endpoints = [(crossings[u].label, si, crossings[v].label, sj) for (u, si, v, sj) in order]
        dirs = [oriented_dir[(ci, si)] for (ci, si, _, _) in endpoints]

        override = {}
        for k in range(6):
            ci_k, si_k, _, _ = endpoints[k]
            _, _, co_p, so_p = endpoints[perm[k]]
            override[(ci_k, si_k)] = next_eid + k
            override[(co_p, so_p)] = next_eid + k

        new_pd = []
        for c in crossings:
            quad = [
                override.get((c.label, si), cs_edge_id[tuple(sorted([(c.label, si), (c.adjacent[si][0].label, c.adjacent[si][1])]))])
                for si in range(4)
            ]
            if c.label in inside_lbls:
                quad = [quad[1], quad[0], quad[3], quad[2]]
            new_pd.append(quad)

        Lm = Link(new_pd)
        if len(Lm.link_components) != 1:
            continue
        Mm = Lm.exterior()
        if Mm.is_isometric_to(target_M):
            hm = Lm.knot_floer_homology()
            exact_hfk_match = (hm["ranks"] == target_hfk["ranks"] and hm["seifert_genus"] == target_hfk["seifert_genus"])
            direct = all(dirs[k] == dirs[perm[k]] for k in range(6))
            rev_ok = all(dirs[k] == -dirs[perm[k]] for k in range(6))
            return {
                "verified_isometric": True,
                "verified_exact_hfk": exact_hfk_match,
                "inside_crossings": len(inside_lbls),
                "outside_crossings": n - len(inside_lbls),
                "dirs_6": dirs,
                "perm": list(perm),
                "direct_orientation": direct,
                "reverse_inside_orientation": rev_ok,
                "mutated_g3": int(hm["seifert_genus"]),
                "mutated_total_rank": int(hm["total_rank"]),
            }
    return {"verified_isometric": False}


def main() -> None:
    c13 = json.loads((ROOT / "v7_open_problems" / "results" / "mutant_hfk_law_corrected.json").read_text())
    c14 = json.loads((ROOT / "v8_livingston_hunt" / "results" / "census_14c_verified_mutants.json").read_text())

    universe_13 = {(p["hi"], p["lo"]) for p in c13["dg4_pos_pairs"] + c13["dg4_zero_pairs"]}
    universe_14 = {(p["hi"], p["lo"]) for p in c14["dg3_pos_pairs"]}
    assert len(universe_13) == 106, f"Expected 106, got {len(universe_13)}"
    assert len(universe_14) == 436, f"Expected 436, got {len(universe_14)}"

    status: dict[tuple[str, str], str] = {}

    r13 = json.loads((RES / "conway_mutation_types.json").read_text())
    for r in r13["dg4_pos"] + r13["dg4_zero"]:
        if r["found"]:
            status[tuple(r["pair"])] = f"4STRAND_1STEP_DEFAULT_{r['hit']['type']}"

    r14 = json.loads((RES / "conway_mutation_types_14c.json").read_text())
    for r in r14["results"]:
        if r["found"]:
            status[tuple(r["pair"])] = f"4STRAND_1STEP_DEFAULT_{r['hit']['type']}"

    for fname in ("resolved_103_mutations.json", "bfs_final_99.json", "resolved_final_68.json", "resolved_final_41.json", "klein4_full_16.json", "final_11_complete.json"):
        d = json.loads((RES / fname).read_text())
        for key in ("resolved", "two_step_resolved", "backtrack_resolved", "bfs3_resolved"):
            for item in d.get(key, []):
                p = tuple(item["pair"])
                hit = item["hit"]
                if isinstance(hit, dict) and hit.get("type") == "6-STRAND_RUBERMAN_MUTATION":
                    status[p] = "6STRAND_RUBERMAN_1STEP"
                else:
                    status[p] = f"4STRAND_{fname.split('.')[0]}"

    all_u = universe_13 | universe_14
    missing = all_u - set(status.keys())
    conway_4s = [p for p, s in status.items() if s.startswith("4STRAND_")]
    ruberman_6s = [p for p, s in status.items() if s.startswith("6STRAND_")]

    print(f"Total universe pairs:        {len(all_u)} (106 <=13c + 436 14c)")
    print(f"4-strand Conway verified:    {len(conway_4s)} / 541")
    print(f"6-strand Ruberman verified:  {len(ruberman_6s)} / 1 -> {ruberman_6s}")
    print(f"Missing / unresolved:        {len(missing)}")
    assert len(missing) == 0 and len(conway_4s) == 541 and len(ruberman_6s) == 1

    rub_check = verify_ruberman_pair()
    print("\nIndependent K14n22589 -> K14n22185 6-strand Ruberman check:")
    for k, v in rub_check.items():
        print(f"  {k:28s}: {v}")
    assert rub_check["verified_isometric"] and rub_check["verified_exact_hfk"]

    out_path = RES / "audit_542_of_542_VERIFIED.json"
    out_path.write_text(json.dumps({
        "universe_total": len(all_u),
        "universe_13c": len(universe_13),
        "universe_14c": len(universe_14),
        "conway_4strand_verified": len(conway_4s),
        "ruberman_6strand_verified": len(ruberman_6s),
        "unresolved": len(missing),
        "conway_template_on_4strand": "541 / 541 (100.000%)",
        "ruberman_pair_audit": rub_check,
    }, indent=2), encoding="utf-8")
    print(f"\nALL ASSERTIONS PASSED! Saved: {out_path}")


if __name__ == "__main__":
    main()
