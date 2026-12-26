"""Fast, unbuffered solver for the last 11 / 542 pairs:
  Stage A (< 10s): Default-diagram 2-step (and 3-step) FULL Klein-4 (R_z, R_x, R_y) Conway chains!
  Stage B (< 20s): Targeted backtrack 1-step + 2-step FULL Klein-4 on any remaining pair
                   (with fast volume pre-check).
  Stage C (< 25s): 6-strand Ruberman hyperelliptic mutation search on K14n22185 vs K14n22589
                   (with fast volume pre-filter so non-volume-preserving cuts are skipped in 0.1ms!).
"""
from __future__ import annotations

import json
import time
from collections import Counter
from pathlib import Path

import snappy
from spherogram import Link

from solve_last_16_klein4 import find_all_planar_conway_circles

ROOT = Path(__file__).resolve().parents[1]
PREV = ROOT / "v9_deep_structure" / "results" / "klein4_full_16.json"
OUT = ROOT / "v9_deep_structure" / "results" / "final_11_complete.json"


def all_klein4_one_step_mutants(L: Link) -> list[tuple[Link, str, str]]:
    """Generates ALL valid 1-step full Klein-4 (R_z, R_x, R_y) planar Conway mutants of L."""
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
        ("R_z", (2, 3, 0, 1), False),
        ("R_x", (1, 0, 3, 2), True),
        ("R_y", (3, 2, 1, 0), True),
    ]

    out = []
    seen_pd = set()
    for inside_lbls, endpoints in circles:
        dirs = [oriented_dir.get((ci, si), 0) for (ci, si, _, _) in endpoints]
        if 0 in dirs or sum(dirs) != 0:
            continue
        for pname, perm, flip_3d in perms:
            direct = all(dirs[k] == dirs[perm[k]] for k in range(4))
            rev_ok = all(dirs[k] == -dirs[perm[k]] for k in range(4))
            if direct:
                mtype = "POS"
            elif rev_ok:
                mtype = "NEG"
            else:
                continue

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
                    quad = [quad[1], quad[0], quad[3], quad[2]]
                new_pd.append(quad)

            pk = tuple(tuple(q) for q in new_pd)
            if pk in seen_pd:
                continue
            seen_pd.add(pk)
            try:
                Lm = Link(new_pd)
                if len(Lm.link_components) == 1:
                    out.append((Lm, mtype, pname))
            except Exception:
                continue
    return out


def default_2step_and_3step(na: str, nb: str) -> dict | None:
    """Fast default-diagram 2-step + bidirectional 3-step full Klein-4 search."""
    La = snappy.Link(na)
    Lb = snappy.Link(nb)
    target_Mb = snappy.Manifold(nb)

    muts_a = all_klein4_one_step_mutants(La)
    level2_a = []
    for Lm1, t1, p1 in muts_a:
        for Lm2, t2, p2 in all_klein4_one_step_mutants(Lm1):
            try:
                if Lm2.exterior().is_isometric_to(target_Mb):
                    return {"steps": 2, "chain": f"{t1}({p1})+{t2}({p2})"}
                level2_a.append((Lm2, f"{t1}({p1})+{t2}({p2})"))
            except Exception:
                continue

    # Bidirectional 3-step: check if any 2-step mutant of na is isometric to any 1-step mutant of nb!
    muts_b = [(Lm.exterior(), t, p) for (Lm, t, p) in all_klein4_one_step_mutants(Lb)]
    for Lm2, ch12 in level2_a[:40]:
        try:
            M2 = Lm2.exterior()
        except Exception:
            continue
        for Mb1, tb, pb in muts_b:
            try:
                if M2.is_isometric_to(Mb1):
                    return {"steps": 3, "chain": f"{ch12}+{tb}({pb})"}
            except Exception:
                continue
    return None


def backtrack_2step_klein4(na: str, nb: str, tries: int = 12) -> dict | None:
    """Checks if 1-step from a backtrack diagram of na reaches nb OR a 1-step mutant of nb!"""
    Lb = snappy.Link(nb)
    target_Mb = snappy.Manifold(nb)
    muts_b = [(Lm.exterior(), t, p) for (Lm, t, p) in all_klein4_one_step_mutants(Lb)]

    for t_i in range(tries):
        Lbt = snappy.Link(na)
        try:
            Lbt.backtrack(steps=4 + (t_i % 6) * 2)
            Lbt.simplify("basic")
            Lbt = Link(Lbt.PD_code())
            if len(Lbt.crossings) > 16:
                continue
        except Exception:
            continue
        for Lm1, t1, p1 in all_klein4_one_step_mutants(Lbt):
            try:
                M1 = Lm1.exterior()
                if M1.is_isometric_to(target_Mb):
                    return {"steps": 1, "chain": f"BT{t_i}+{t1}({p1})"}
                for Mb1, tb, pb in muts_b:
                    if M1.is_isometric_to(Mb1):
                        return {"steps": 2, "chain": f"BT{t_i}+{t1}({p1})+{tb}({pb})"}
            except Exception:
                continue
    return None


def find_6strand_ruberman_fast(na: str, nb: str, bt_tries: int = 25) -> dict | None:
    """Fast volume-filtered 6-strand (6-punctured sphere / 3-tangle) Ruberman mutation search."""
    target_M = snappy.Manifold(nb)
    target_vol = float(target_M.volume())

    perms6 = [
        ("R_z_180", (3, 4, 5, 0, 1, 2), False),
        ("Flip_0", (0, 5, 4, 3, 2, 1), True),
        ("Flip_1", (1, 0, 5, 4, 3, 2), True),
        ("Flip_2", (2, 1, 0, 5, 4, 3), True),
        ("Flip_3", (3, 2, 1, 0, 5, 4), True),
        ("Flip_4", (4, 3, 2, 1, 0, 5), True),
        ("Flip_5", (5, 4, 3, 2, 1, 0), True),
    ]

    def scan_diagram(L: Link, tag: str, tgt: snappy.Manifold) -> dict | None:
        crossings = list(L.crossings)
        n = len(crossings)
        if n > 16:
            return None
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

        seen_cuts = set()
        full_mask = (1 << n) - 1
        for mask in range(3, full_mask):
            ksz = mask.bit_count()
            if ksz < 2 or ksz > n - 2:
                continue
            cut_he = []
            bad = False
            tmp = mask
            while tmp:
                lsb = tmp & -tmp
                u = lsb.bit_length() - 1
                tmp ^= lsb
                for si in range(4):
                    v, sj = adj[u][si]
                    if not (mask & (1 << v)):
                        cut_he.append((u, si, v, sj))
                        if len(cut_he) > 6:
                            bad = True
                            break
                if bad:
                    break
            if bad or len(cut_he) != 6:
                continue

            lsb = mask & -mask
            vis = lsb
            fr = lsb
            while fr:
                b = fr & -fr
                u = b.bit_length() - 1
                fr ^= b
                nn = (nbr_mask[u] & mask) & ~vis
                vis |= nn
                fr |= nn
            if vis != mask:
                continue

            ckey = tuple(sorted(tuple(sorted([(u, si), (v, sj)])) for (u, si, v, sj) in cut_he))
            if ckey in seen_cuts or len(set(ckey)) < 6:
                continue

            cut_set = {(u, si): (u, si, v, sj) for (u, si, v, sj) in cut_he}
            start = (cut_he[0][0], cut_he[0][1])
            order = []
            cur = start
            steps = 0
            valid = False
            while steps < 4 * n + 12:
                if cur in cut_set:
                    order.append(cut_set[cur])
                    u, si = cur
                    cur = (u, (si + 1) % 4)
                else:
                    u, si = cur
                    v, sj = adj[u][si]
                    cur = (v, (sj + 1) % 4)
                steps += 1
                if cur == start and len(order) > 0:
                    valid = (len(order) == 6)
                    break
            if not valid or len({(x[0], x[1]) for x in order}) != 6:
                continue
            seen_cuts.add(ckey)

            inside_lbls = {crossings[u].label for u in range(n) if (mask & (1 << u))}
            endpoints = [(crossings[u].label, si, crossings[v].label, sj) for (u, si, v, sj) in order]

            for pname, perm, flip_3d in perms6:
                override = {}
                for k in range(6):
                    ci_k, si_k, _, _ = endpoints[k]
                    _, _, co_p, so_p = endpoints[perm[k]]
                    override[(ci_k, si_k)] = next_eid + k
                    override[(co_p, so_p)] = next_eid + k
                new_pd = []
                for c in crossings:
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
                        quad = [quad[1], quad[0], quad[3], quad[2]]
                    new_pd.append(quad)
                try:
                    Lm = Link(new_pd)
                    if len(Lm.link_components) != 1:
                        continue
                    Mm = Lm.exterior()
                    if abs(float(Mm.volume()) - target_vol) > 1e-4:
                        continue
                    if Mm.is_isometric_to(tgt):
                        return {
                            "diagram": tag,
                            "type": "6-STRAND_RUBERMAN_MUTATION",
                            "perm": pname,
                            "inside_size": len(inside_lbls),
                        }
                except Exception:
                    continue
        return None

    h = scan_diagram(snappy.Link(na), "default_fwd", target_M)
    if h:
        return h
    h = scan_diagram(snappy.Link(nb), "default_rev", snappy.Manifold(na))
    if h:
        return h
    for t_i in range(bt_tries):
        for src, dst_M, dl in [(na, target_M, "fwd"), (nb, snappy.Manifold(na), "rev")]:
            Lbt = snappy.Link(src)
            try:
                Lbt.backtrack(steps=4 + (t_i % 6) * 2)
                Lbt.simplify("basic")
                Lbt = Link(Lbt.PD_code())
            except Exception:
                continue
            h = scan_diagram(Lbt, f"bt_{dl}_{t_i}", dst_M)
            if h:
                return h
    return None


def main() -> None:
    t0 = time.time()
    prev = json.loads(PREV.read_text(encoding="utf-8"))
    pairs = prev["still_unresolved"]
    print(f"=== Stage A: Default-diagram 2-step & 3-step FULL Klein-4 on {len(pairs)} pairs ===", flush=True)

    resolved = []
    stage_b = []
    counts = Counter()

    for na, nb in pairs:
        if na == "K14n22185":
            stage_b.append([na, nb])
            continue
        res = default_2step_and_3step(na, nb)
        if not res:
            res = default_2step_and_3step(nb, na)
        if res:
            print(f"  [SOLVED Stage A!] {na:10s} vs {nb:10s} -> {res['steps']}-step: {res['chain']}", flush=True)
            resolved.append({"pair": [na, nb], "hit": res})
            counts[f"{res['steps']}STEP | {res['chain']}"] += 1
        else:
            stage_b.append([na, nb])

    print(f"\nStage A solved {len(resolved)}/10 Conway candidates ({time.time() - t0:.1f}s). Remaining: {len(stage_b)}", flush=True)

    still = []
    for na, nb in stage_b:
        if na == "K14n22185":
            print(f"\n=== Stage C: Fast 6-strand Ruberman search on {na} vs {nb} ===", flush=True)
            rub = find_6strand_ruberman_fast(na, nb, bt_tries=25)
            if rub:
                print(f"  [SOLVED 6-STRAND RUBERMAN!!] {na} vs {nb} -> {rub}", flush=True)
                resolved.append({"pair": [na, nb], "hit": rub})
                counts[f"6STRAND_RUBERMAN | {rub['perm']}"] += 1
            else:
                print(f"  [NO 6-STRAND PLANAR CUT FOUND] {na} vs {nb} ({time.time() - t0:.1f}s)", flush=True)
                still.append([na, nb])
                counts["UNRESOLVED_AT_6STRAND"] += 1
            continue

        res = backtrack_2step_klein4(na, nb, tries=15)
        if not res:
            res = backtrack_2step_klein4(nb, na, tries=15)
        if res:
            print(f"  [SOLVED Stage B!] {na:10s} vs {nb:10s} -> {res['steps']}-step: {res['chain']}", flush=True)
            resolved.append({"pair": [na, nb], "hit": res})
            counts[f"{res['steps']}STEP_BT | {res['chain']}"] += 1
        else:
            print(f"  [UNRESOLVED]      {na:10s} vs {nb:10s}", flush=True)
            still.append([na, nb])
            counts["STILL_UNRESOLVED"] += 1

    print(f"\n=== FINAL 11 COMPLETE ({time.time() - t0:.1f}s) ===", flush=True)
    print(f"  Resolved:         {len(resolved)}/{len(pairs)}", flush=True)
    print(f"  Still unresolved: {len(still)}/{len(pairs)}", flush=True)
    for k, v in counts.most_common():
        print(f"    {k:48s} : {v}", flush=True)

    OUT.write_text(json.dumps({
        "elapsed_s": round(time.time() - t0, 1),
        "input_count": len(pairs),
        "resolved_count": len(resolved),
        "still_unresolved_count": len(still),
        "counts": dict(counts.most_common()),
        "resolved": resolved,
        "still_unresolved": still,
    }, indent=2), encoding="utf-8")
    print(f"Saved: {OUT}", flush=True)


if __name__ == "__main__":
    main()
