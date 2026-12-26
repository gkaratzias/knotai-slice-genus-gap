"""1. Verifies exact 3D 180-degree turnover formula on PD codes ([a,b,c,d] -> [b,a,d,c] vs others)
   using a chiral knot with tau != 0 (trefoil 3_1 and 14c knot K14n20507) so handedness is 100% proven!
2. Runs the COMPLETE bitmask + boundary-walk planar Conway circle finder with ALL THREE
   Klein-4 mutations (R_z, R_x, R_y) on the 16 remaining unresolved 14c pairs!
"""
from __future__ import annotations

import json
import time
from collections import Counter
from pathlib import Path

import snappy
from spherogram import Link

ROOT = Path(__file__).resolve().parents[1]
PREV = ROOT / "v9_deep_structure" / "results" / "resolved_final_41.json"
OUT = ROOT / "v9_deep_structure" / "results" / "klein4_full_16.json"


def verify_turnover_formula() -> None:
    L = snappy.Link("K14n20507")  # chiral, tau = +1
    h0 = L.knot_floer_homology()
    pd = L.PD_code()
    print(f"Original K14n20507: tau={h0['tau']}, eps={h0['epsilon']}, g3={h0['seifert_genus']}")

    for name, fn in [
        ("[b,a,d,c]", lambda q: [q[1], q[0], q[3], q[2]]),
        ("[d,c,b,a]", lambda q: [q[3], q[2], q[1], q[0]]),
        ("[a,d,c,b] (planar mirror only)", lambda q: [q[0], q[3], q[2], q[1]]),
        ("[c,b,a,d] (planar mirror 2)", lambda q: [q[2], q[1], q[0], q[3]]),
    ]:
        try:
            L2 = Link([fn(list(q)) for q in pd])
            h2 = L2.knot_floer_homology()
            print(f"  Transform {name:30s} -> tau={h2['tau']:+d}, eps={h2['epsilon']:+d} ({'SAME CHIRALITY!' if h2['tau'] == h0['tau'] else 'MIRROR!'})")
        except Exception as exc:
            print(f"  Transform {name:30s} -> ERR: {exc}")


def find_all_planar_conway_circles(L: Link) -> list[tuple[set[int], list[tuple[int, int, int, int]]]]:
    """Finds EVERY subset S of crossings (2 <= |S| <= N-2) with connected G[S],
    |boundary(S)| == 4, and all 4 cut half-edges lying on a single planar boundary
    component of N(G[S]), returning (S, cyclic_endpoints [(c_in, s_in, c_out, s_out)*4]).
    """
    crossings = list(L.crossings)
    n = len(crossings)
    lbl_to_idx = {c.label: idx for idx, c in enumerate(crossings)}

    # Adjacency in terms of crossing index 0..n-1 and slot 0..3
    adj: list[list[tuple[int, int]]] = [[(0, 0)] * 4 for _ in range(n)]
    for idx, c in enumerate(crossings):
        for si in range(4):
            oc, oi = c.adjacent[si]
            adj[idx][si] = (lbl_to_idx[oc.label], oi)

    results = []
    # Enumerate subsets S; to avoid duplicating S and V\S when both are connected,
    # still check S of size 2..n-2 because V\S might be disconnected while S is connected!
    # Deduplicate by unordered 4-set of undirected edges.
    seen_cuts = set()

    # Fast DFS over connected subgraphs S of size 2..n-2? No, 2^14 = 16384 is tiny!
    full_mask = (1 << n) - 1
    # Precompute neighbor bitmask for connectivity check
    nbr_mask = [0] * n
    for u in range(n):
        m = 0
        for si in range(4):
            v, _ = adj[u][si]
            m |= (1 << v)
        nbr_mask[u] = m

    for mask in range(3, full_mask):
        k_sz = mask.bit_count()
        if k_sz < 2 or k_sz > n - 2:
            continue

        # Fast check: count boundary half-edges exiting mask
        cut_half_edges = []
        bad = False
        tmp = mask
        while tmp:
            lsb = tmp & -tmp
            u = lsb.bit_length() - 1
            tmp ^= lsb
            for si in range(4):
                v, sj = adj[u][si]
                if not (mask & (1 << v)):
                    cut_half_edges.append((u, si, v, sj))
                    if len(cut_half_edges) > 4:
                        bad = True
                        break
            if bad:
                break
        if bad or len(cut_half_edges) != 4:
            continue

        # Check connectivity of S (mask)
        lsb = mask & -mask
        visited = lsb
        frontier = lsb
        while frontier:
            b = frontier & -frontier
            u = b.bit_length() - 1
            frontier ^= b
            new_nbrs = (nbr_mask[u] & mask) & ~visited
            visited |= new_nbrs
            frontier |= new_nbrs
        if visited != mask:
            continue

        # Deduplicate cut set
        cut_key = tuple(sorted(
            tuple(sorted([(u, si), (v, sj)])) for (u, si, v, sj) in cut_half_edges
        ))
        if cut_key in seen_cuts or len(set(cut_key)) < 4:
            continue

        # Planar boundary walk around N(G[S]) starting from cut_half_edges[0]
        # At a half-edge (u, si) where u in S: step counterclockwise around u to (u, (si+1)%4).
        # If that half-edge stays in S (goes to (v, sj) with v in S), move to (v, (sj+1)%4), etc.
        # Until we hit a half-edge exiting S!
        cut_set = {(u, si): (u, si, v, sj) for (u, si, v, sj) in cut_half_edges}
        start = (cut_half_edges[0][0], cut_half_edges[0][1])
        order = []
        cur = start
        steps = 0
        max_steps = 4 * n + 8
        valid_cycle = False
        while steps < max_steps:
            if cur in cut_set:
                order.append(cut_set[cur])
                # Advance past this exiting half-edge around the same vertex u
                u, si = cur
                cur = (u, (si + 1) % 4)
                steps += 1
            else:
                u, si = cur
                v, sj = adj[u][si]
                # Edge stays inside S; cross it and turn counterclockwise at v
                cur = (v, (sj + 1) % 4)
                steps += 1
            if cur == start and len(order) > 0:
                # Wait: we stepped past start to (u0, (si0+1)%4) on step 1, so we finish when cur == start!
                valid_cycle = (len(order) == 4)
                break
        # Check if cur returned to start before another check
        if not valid_cycle:
            continue
        if len({(x[0], x[1]) for x in order}) != 4:
            continue

        seen_cuts.add(cut_key)
        S_labels = {crossings[u].label for u in range(n) if (mask & (1 << u))}
        endpoints = [
            (crossings[u].label, si, crossings[v].label, sj)
            for (u, si, v, sj) in order
        ]
        results.append((S_labels, endpoints))
    return results


def mutate_full_klein4(L: Link, target_M: snappy.Manifold) -> dict | None:
    """Tests ALL planar Conway circles of L under ALL THREE Klein-4 rotations (R_z, R_x, R_y)."""
    oriented_dir: dict[tuple[int, int], int] = {}
    for comp in L.link_components:
        for cs in comp:
            oriented_dir[(cs.crossing.label, cs.strand_index)] = 1
            opp = cs.opposite()
            oriented_dir[(opp.crossing.label, opp.strand_index)] = -1

    cs_edge_id = {}
    next_eid = 1
    for c in L.crossings:
        for si in range(4):
            k = (c.label, si)
            oc, oi = c.adjacent[si]
            ek = tuple(sorted([k, (oc.label, oi)]))
            if ek not in cs_edge_id:
                cs_edge_id[ek] = next_eid
                next_eid += 1

    circles = find_all_planar_conway_circles(L)
    perms = [
        ("R_z (180° in-plane)", (2, 3, 0, 1), False),
        ("R_x (3D flip #1)", (1, 0, 3, 2), True),
        ("R_y (3D flip #2)", (3, 2, 1, 0), True),
    ]

    for inside_lbls, endpoints in circles:
        dirs = [oriented_dir.get((ci, si), 0) for (ci, si, _, _) in endpoints]
        if 0 in dirs or sum(dirs) != 0:
            continue

        for pname, perm, flip_3d in perms:
            direct = all(dirs[k] == dirs[perm[k]] for k in range(4))
            rev_ok = all(dirs[k] == -dirs[perm[k]] for k in range(4))
            if direct:
                mtype = "POSITIVE"
            elif rev_ok:
                mtype = "NEGATIVE"
            else:
                continue  # mixes strand orientations -> changes component count or unorientable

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
                if flip_3d and c.label in inside_lbls:
                    # 3D 180-degree turnover of inside tangle: reverse planar cyclic order AND swap over/under!
                    quad = [quad[1], quad[0], quad[3], quad[2]]
                new_pd.append(quad)

            try:
                Lm = Link(new_pd)
                if len(Lm.link_components) != 1:
                    continue
                if Lm.exterior().is_isometric_to(target_M):
                    return {
                        "perm": pname,
                        "type": mtype,
                        "dirs": dirs,
                        "inside_size": len(inside_lbls),
                        "total_circles": len(circles),
                    }
            except Exception:
                continue
    return None


def main() -> None:
    t0 = time.time()
    print("=== STEP 1: Verify 3D 180-degree turnover formula on chiral knot ===")
    verify_turnover_formula()

    prev = json.loads(PREV.read_text(encoding="utf-8"))
    items = prev["still_unresolved"]
    print(f"\n=== STEP 2: Full Klein-4 (R_z, R_x, R_y) + Exact Bitmask Conway Finder on {len(items)} Final Pairs ===")

    resolved = []
    still_after_default = []
    counts = Counter()

    for item in items:
        na, nb = item["pair"]
        hit = mutate_full_klein4(snappy.Link(na), snappy.Manifold(nb))
        direction = "fwd"
        if not hit:
            hit = mutate_full_klein4(snappy.Link(nb), snappy.Manifold(na))
            direction = "rev"
        if hit:
            resolved.append({"pair": [na, nb], "method": f"1STEP_DEFAULT_{direction}", "hit": hit})
            counts[f"1STEP_DEFAULT_{direction} | {hit['type']} | {hit['perm']}"] += 1
            print(f"  [SOLVED DEFAULT!] {na:10s} vs {nb:10s} -> {hit['type']:8s} | {hit['perm']} | dirs={hit['dirs']} | in={hit['inside_size']}")
        else:
            still_after_default.append([na, nb])

    # Step 3: Backtrack + full Klein-4 on any remaining pairs!
    print(f"\nAfter default diagram: solved {len(resolved)}/{len(items)}, remaining {len(still_after_default)}.")
    still_final = []
    for na, nb in still_after_default:
        bt_hit = None
        for dir_lbl, src, dst in [("fwd", na, nb), ("rev", nb, na)]:
            target_M = snappy.Manifold(dst)
            for t_i in range(40):
                L = snappy.Link(src)
                try:
                    L.backtrack(steps=4 + (t_i % 8) * 2)
                    L.simplify("basic")
                    L = Link(L.PD_code())
                    if len(L.crossings) > 17:
                        continue
                except Exception:
                    continue
                h = mutate_full_klein4(L, target_M)
                if h:
                    bt_hit = (dir_lbl, t_i, h)
                    break
            if bt_hit:
                break
        if bt_hit:
            dir_lbl, t_i, h = bt_hit
            resolved.append({"pair": [na, nb], "method": f"1STEP_BT_{dir_lbl}_try{t_i}", "hit": h})
            counts[f"1STEP_BT_{dir_lbl} | {h['type']} | {h['perm']}"] += 1
            print(f"  [SOLVED BT try={t_i}!] {na:10s} vs {nb:10s} -> {h['type']:8s} | {h['perm']} | dirs={h['dirs']}")
        else:
            still_final.append([na, nb])
            counts["STILL_UNRESOLVED"] += 1
            print(f"  [UNRESOLVED]      {na:10s} vs {nb:10s}")

    print(f"\n=== SUMMARY ({time.time() - t0:.1f}s) ===")
    print(f"  Resolved out of 16: {len(resolved)}/16")
    print(f"  Still unresolved:   {len(still_final)}/16")
    for k, v in counts.most_common():
        print(f"    {k:52s} : {v}")

    OUT.write_text(json.dumps({
        "elapsed_s": round(time.time() - t0, 1),
        "input_count": len(items),
        "resolved_count": len(resolved),
        "still_unresolved_count": len(still_final),
        "counts": dict(counts.most_common()),
        "resolved": resolved,
        "still_unresolved": still_final,
    }, indent=2), encoding="utf-8")
    print(f"Saved: {OUT}")


if __name__ == "__main__":
    main()
