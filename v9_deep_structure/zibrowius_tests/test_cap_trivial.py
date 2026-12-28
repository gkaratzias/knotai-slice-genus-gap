"""Test Conway mutations along certified cap-trivial tangles (exact kht++ -d
doubled 1-1 knot construction: one closure is verified to be the unknot!).

For a 1-1 knot tangle K (obtained by cutting a knot open at one strand),
doubling the strand replaces each crossing with a 2x2 block of 4 crossings
and turns K into a 4-ended tangle whose H-closure (capping the two top ends
and the two bottom ends) pulls straight back to the UNKNOT — a textbook
cap-trivial tangle!

Tests each certified cap-trivial tangle against:
  - pretzel / B3 / B4 tangles
  - Zibrowius's non-algebraic tangles (T_16n197566, T_a, T_b)
Checks isometry distinction, delta-invariance, mult(t+1) (total and per-slice),
and fixed sign of Q(t) = D(t) / ((t-1)^2 (t+1)^4).
"""
from __future__ import annotations

import collections
import json
import os
import random
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
LEMMA_D = os.path.normpath(os.path.join(HERE, "..", "lemma_d_hunt"))
sys.path.insert(0, LEMMA_D)
sys.dont_write_bytecode = True

import snappy
from spherogram import Link
import test_possibility_b as P
from hunt_lemma_d import (
    TanglePD,
    b3_tangle,
    b4_capped_tangle,
    hsum,
    numerator_glue,
    pretzel_tangle,
    vtwist,
)
from test_t_ckmc import div_once, mult_at, parse_kht_morse, poly_vec
from test_zibrowius_suite import eval_pair, parse_auto, ZIB_TANGLES


def double_1_1_knot_to_cap_trivial(knot_name: str, cut_crossing_idx: int = 0) -> TanglePD:
    """Cut a knot at one strand of its PD code, then double every strand to
    produce a 4-ended cap-trivial tangle [SW, SE, NW, NE]."""
    L = snappy.Link(knot_name)
    pd = L.PD_code(min_strand_index=1)
    # Pick an edge appearing twice: cut it into two boundary ends (top, bot)
    cut_edge = pd[cut_crossing_idx][0]
    new_e = max(x for q in pd for x in q) + 1
    # Replace first occurrence of cut_edge with top_e, second with bot_e
    top_e, bot_e = new_e, new_e + 1
    seen = 0
    pd_cut = []
    for q in pd:
        nq = []
        for x in q:
            if x == cut_edge:
                nq.append(top_e if seen == 0 else bot_e)
                seen += 1
            else:
                nq.append(x)
        pd_cut.append(nq)
    assert seen == 2

    # For every edge e in the cut diagram, replace it by a pair (e_L, e_R)
    # oriented consistently along the crossing strands:
    # In PD [a, b, c, d]: (a -> c) is under-strand, (b <-> d) is over-strand.
    # For a doubled crossing with under=(a1,a2)->(c1,c2) and over=(b1,b2)<->(d1,d2):
    # We assign fresh internal edges so the 2x2 crossing block is planar.
    nxt = 1
    edge_pair = {}
    all_edges = sorted({x for q in pd_cut for x in q})
    for e in all_edges:
        edge_pair[e] = (nxt, nxt + 1)
        nxt += 2

    # Build 2x2 crossing block:
    #   Port 0 (a): (a0, a1) entering under-strand left->right (from outside CCW)
    #   Port 1 (b): (b0, b1)
    #   Port 2 (c): (c0, c1)
    #   Port 3 (d): (d0, d1)
    # Note: to keep consistent ribbon orientation along edges, we track each
    # directed half-edge occurrence (ci, port). Even simpler: use Spherogram's
    # parallel-strand orientation via crossing ports directly!
    # At each edge e connecting (c1, p1) to (c2, p2), if e_L attaches to the
    # "left" side looking from c1 -> c2, it attaches to the "right" side looking
    # from c2 -> c1!
    occ = collections.defaultdict(list)
    for ci, q in enumerate(pd_cut):
        for p, e in enumerate(q):
            occ[e].append((ci, p))

    # Assign (left_label, right_label) for each crossing port (ci, p)
    port_lbl = {}
    for e, ends in occ.items():
        e0, e1 = edge_pair[e]
        if len(ends) == 2:
            # Opposite sides at opposite ends keeps the ribbon untwisted (planar!)
            port_lbl[ends[0]] = (e0, e1)
            port_lbl[ends[1]] = (e1, e0)
        else:
            port_lbl[ends[0]] = (e0, e1)

    new_pd = []
    for ci in range(len(pd_cut)):
        aL, aR = port_lbl[(ci, 0)]
        bL, bR = port_lbl[(ci, 1)]
        cL, cR = port_lbl[(ci, 2)]
        dL, dR = port_lbl[(ci, 3)]
        # Internal 2x2 grid edges:
        #   under strand 0 (aR -> cL) crosses over strand 0 (bR -> dL) at c00
        #   under strand 0 crosses over strand 1 (bL -> dR) at c01
        #   under strand 1 (aL -> cR) crosses over strand 0 at c10
        #   under strand 1 crosses over strand 1 at c11
        u0m = nxt; u1m = nxt + 1; o0m = nxt + 2; o1m = nxt + 3
        nxt += 4
        # Standard CCW [in_under, out_over_right, out_under, in_over_left]:
        # Verify adjacency:
        #   c00: under aR -> u0m, over bR -> o0m? Check CCW order around grid:
        #     Looking from above, a at bottom, b at right, c at top, d at left:
        #       aR (bottom-right) -> u0m -> cL (top-right)?
        #       Let's match the exact cyclic order (a, b, c, d) = (S, E, N, W):
        #         S = [aL(SW), aR(SE)]  -> going CCW: aL, aR
        #         E = [bL(SE), bR(NE)]  -> going CCW: bL, bR
        #         N = [cL(NE), cR(NW)]  -> going CCW: cL, cR
        #         W = [dL(NW), dR(SW)]  -> going CCW: dL, dR
        #       2x2 grid of (S, E, N, W):
        #         SE corner (c_se): S=aR, E=bL, N=u0m, W=o0m
        #         NE corner (c_ne): S=u0m, E=bR, N=cL, W=o1m
        #         NW corner (c_nw): S=u1m, E=o1m, N=cR, W=dL
        #         SW corner (c_sw): S=aL, E=o0m, N=u1m, W=dR
        new_pd.append([aR, bL, u0m, o0m])
        new_pd.append([u0m, bR, cL, o1m])
        new_pd.append([u1m, o1m, cR, dL])
        new_pd.append([aL, o0m, u1m, dR])

    tL, tR = edge_pair[top_e]
    bL, bR = edge_pair[bot_e]
    # Note: boundary [SW, SE, NW, NE] = [bL, bR, tR, tL] -> matching V ((0-2)(1-3))
    bnd = [bL, bR, tR, tL]
    return TanglePD(new_pd, bnd)


def is_closure_unknot(t: TanglePD, mode: str) -> bool:
    b = t.boundary  # [SW, SE, NW, NE]
    rep = {b[1]: b[0], b[3]: b[2]} if mode == "H" else {b[2]: b[0], b[3]: b[1]}
    def sub(e):
        while e in rep:
            e = rep[e]
        return e
    pd = [[sub(x) for x in q] for q in t.pd]
    try:
        L = Link(pd)
    except ValueError:
        return False
    if len(L.link_components) != 1:
        return False
    L.backtrack(25)
    L.simplify("global")
    if len(L.crossings) == 0:
        return True
    h, _ = P.hfk_laurent(L)
    return sum(h.values()) == 1


def main():
    t0 = time.time()
    # Build genuine cap-trivial tangles from doubled 1-1 knots (3_1, 4_1, 5_1, 5_2, 6_1)
    # Note: 3_1 -> 12c, 4_1 -> 16c, 5_1 -> 20c, 5_2 -> 20c, 6_1 -> 24c
    knot_names = ["3_1", "4_1", "5_1", "5_2"]
    cap_tangles = {}
    for kn in knot_names:
        try:
            t = double_1_1_knot_to_cap_trivial(kn)
            ok_h = is_closure_unknot(t, "H")
            ok_v = is_closure_unknot(t, "V")
            print(f"[CAP-TRIVIAL] d({kn}): {len(t.pd)}c, match={t.matching()}, H-unknot={ok_h}, V-unknot={ok_v}")
            if ok_h or ok_v:
                cap_tangles[f"d({kn})"] = t
        except Exception as e:
            print(f"[FAIL] d({kn}): {e}")

    # Also test against Zibrowius's small non-algebraic tangles & pretzels & B3
    partners = [
        ("pretz(3,-3)", pretzel_tangle(3, -3)),
        ("pretz(3,-5)", pretzel_tangle(3, -5)),
        ("pretz(2,-3)", pretzel_tangle(2, -3)),
        ("pretz(3,3,-2)", pretzel_tangle(3, 3, -2)),
        ("pretz(2,-3,5)", pretzel_tangle(2, -3, 5)),
        ("pretz(-3,3,-5)", pretzel_tangle(-3, 3, -5)),
        ("B3[1,-2,1,1]", b3_tangle([1, -2, 1, 1], close_strand=2)),
        ("B3[1,2,-1,-2]", b3_tangle([1, 2, -1, -2], close_strand=0)),
        ("B3[2,-1,2,-1]", b3_tangle([2, -1, 2, -1], close_strand=2)),
        ("B3[-1,2,-1,2,2]", b3_tangle([-1, 2, -1, 2, 2], close_strand=0)),
    ]
    for zn in ("T_16n197566", "T_a", "T_b"):
        w, nt = ZIB_TANGLES[zn]
        partners.append((zn, parse_auto(w, nt)))

    stats = collections.Counter()
    hits = []
    for cname, ct in cap_tangles.items():
        for pname, pt in partners:
            if time.time() - t0 > 180:
                break
            for kind in ("R_x", "R_y", "R_z"):
                r = eval_pair(f"{cname} | {pname}", ct, pt, kind, max_c=36)
                stats[r["status"]] += 1
                if r["status"] == "HIT":
                    hits.append(r)
                    print(f"[HIT] {cname} | {pname} ({kind}) c={r['simp_c']} mult={r['mult_t_plus_1']} "
                          f"delta_bad={r['delta_bad']} Q_fixed={r['Q_fixed']} slices={r['slice_mults']} Q={r['Q']}", flush=True)

    out = {
        "elapsed_s": round(time.time() - t0, 1),
        "certified_cap_trivial": list(cap_tangles.keys()),
        "stats": dict(stats),
        "hits": hits,
    }
    out_path = os.path.join(HERE, "cap_trivial_results.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\nDone in {out['elapsed_s']}s. stats={dict(stats)}, hits={len(hits)}")
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
