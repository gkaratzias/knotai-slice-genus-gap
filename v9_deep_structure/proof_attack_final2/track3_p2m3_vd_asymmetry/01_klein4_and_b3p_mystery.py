"""Track 3 Script 1:
1. Verify exact Klein-4 permutations (R_x, R_y, R_z) in hunt_lemma_d.py's [SW, SE, NW, NE]
   and Zibrowius's [1=NW, 2=SW, 3=SE, 4=NE] conventions, and verify the exact oriented
   mutation action on i_n(0/1; {2,3}) + i_n(0/1; {4,1}) for v_w in {H, V, D}.
2. Check exact H-closure and V-closure (and D-closure) HFK of the probes:
     - rot90(B3P[1, -2, -2, -2])            (pure 0/1, w=54)
     - rot90(B3[1, 2, -1, 2, 1, -2, 1, -2]) (pure 0/1, w=18)
     - rot90(B3[2, -1, -1, 2, 2, 1, -2])    (0/1: 16, 2/3: 2)
   and test each probe's own R_x/R_y/R_z symmetry against P(2,-3)[V] and P(2,-3)*v1[D].
3. Test the exact pairing of P(2,-3) and P(2,-3)*v1 with all 3 probes across all 3 mutations.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
TRACK_C = ROOT / "v9_deep_structure" / "proof_attack_final" / "track_c_pure3b_check"
CASE3B = ROOT / "v9_deep_structure" / "case3b_round2"
sys.path.insert(0, str(ROOT / "v9_deep_structure" / "lemma_d_hunt"))
sys.path.insert(0, str(CASE3B))

from hunt_lemma_d import TanglePD, numerator_glue, pretzel_tangle, vsum, vtwist
import test_possibility_b as P


def zib_perm_of_mutate(kind: str) -> dict[int, int]:
    """Return Zibrowius puncture permutation {1: p(1), 2: p(2), 3: p(3), 4: p(4)}
    induced by TanglePD.mutate(kind).
    In hunt_lemma_d.py: boundary = [SW, SE, NW, NE] = [2, 3, 1, 4].
    """
    dummy = TanglePD([], [2, 3, 1, 4])
    mut = dummy.mutate(kind)
    # dummy.boundary[i] is Zibrowius label at slot i; mut.boundary[i] is which old label moves to slot i.
    # So old label x moves to new slot i => new label at slot i is dummy.boundary[i].
    return {mut.boundary[i]: dummy.boundary[i] for i in range(4)}


def perm_str(p: dict[int, int]) -> str:
    seen = set()
    cycles = []
    for x in (1, 2, 3, 4):
        if x in seen:
            continue
        cyc = []
        cur = x
        while cur not in seen:
            seen.add(cur)
            cyc.append(cur)
            cur = p[cur]
        cycles.append("(" + "".join(str(c) for c in cyc) + ")")
    return "".join(cycles)


def pair_action(p: dict[int, int], pair_a: frozenset[int], pair_b: frozenset[int]) -> str:
    img = frozenset(p[x] for x in pair_a)
    if img == pair_a:
        return "FIX"
    if img == pair_b:
        return "SWAP"
    raise AssertionError(f"Unexpected image {img}")


def hfk_diff(T1: TanglePD, T2: TanglePD, k: str) -> tuple[int, dict, str]:
    A = numerator_glue(T1, T2)
    B = numerator_glue(T1, T2.mutate(k))
    assert len(A.link_components) == 1 and len(B.link_components) == 1
    A.simplify("global")
    B.simplify("global")
    h, _ = P.hfk_laurent(A)
    g, _ = P.hfk_laurent(B)
    diff = {q: h.get(q, 0) - g.get(q, 0) for q in set(h) | set(g) if h.get(q, 0) != g.get(q, 0)}
    try:
        iso = "same" if A.exterior().is_isometric_to(B.exterior()) else "distinct"
    except Exception:
        iso = "undecided"
    return len(diff), diff, iso


def v_closure_link(T: TanglePD):
    """Denominator closure: connect SW(0)-NW(2) and SE(1)-NE(3) -> pairs with V (1/0)."""
    rep = {T.boundary[2]: T.boundary[0], T.boundary[3]: T.boundary[1]}
    def sub(e):
        while e in rep:
            e = rep[e]
        return e
    pd = [[sub(x) for x in q] for q in T.pd]
    vals = sorted({x for q in pd for x in q})
    mp = {v: i + 1 for i, v in enumerate(vals)}
    from spherogram import Link
    return Link([[mp[x] for x in q] for q in pd])


def h_closure_link(T: TanglePD):
    """Numerator closure: connect SW(0)-SE(1) and NW(2)-NE(3) -> pairs with H (0/1)."""
    rep = {T.boundary[1]: T.boundary[0], T.boundary[3]: T.boundary[2]}
    def sub(e):
        while e in rep:
            e = rep[e]
        return e
    pd = [[sub(x) for x in q] for q in T.pd]
    vals = sorted({x for q in pd for x in q})
    mp = {v: i + 1 for i, v in enumerate(vals)}
    from spherogram import Link
    return Link([[mp[x] for x in q] for q in pd])


def hfk_closure_summary(T: TanglePD, Q_tangle: TanglePD | str) -> tuple[int, list, int]:
    if Q_tangle == "V":
        L = v_closure_link(T)
    elif Q_tangle == "H":
        L = h_closure_link(T)
    else:
        L = numerator_glue(T, Q_tangle)
    ncomp = len(L.link_components)
    if ncomp != 1:
        return -1, [], ncomp
    L.simplify("global")
    h, _ = P.hfk_laurent(L)
    rk = sum(h.values())
    return rk, sorted(h.items()), ncomp


def rational_tangle(p: int, q: int) -> TanglePD | str:
    """Build standard rational tangle of slope p/q using twists from infinity or zero.
    Simple subset covering H, V, D matchings:
      H-matching: 0/1 = 'H', 2/1, -2/1
      V-matching: 1/0 = 'V', 1/2, -1/2
      D-matching: 1/1, -1/1, 1/3, -1/3, 3/1, -3/1
    """
    if (p, q) == (0, 1):
        return "H"
    if (p, q) == (1, 0):
        return "V"
    if (p, q) == (1, 1):
        return vtwist(1)
    if (p, q) == (-1, 1):
        return vtwist(-1)
    if (p, q) == (1, 3):
        return vtwist(3)
    if (p, q) == (-1, 3):
        return vtwist(-3)
    if (p, q) == (3, 1):
        return pretzel_tangle(1, 1, 1)
    if (p, q) == (-3, 1):
        return pretzel_tangle(-1, -1, -1)
    if (p, q) == (1, 2):
        return vtwist(2)
    if (p, q) == (-1, 2):
        return vtwist(-2)
    if (p, q) == (2, 1):
        return pretzel_tangle(1, 1)
    if (p, q) == (-2, 1):
        return pretzel_tangle(-1, -1)
    raise ValueError((p, q))


def is_u_symmetric(h_list: list) -> bool:
    d = dict(h_list)
    return all(d.get((-a, dl), 0) == v for (a, dl), v in d.items())


def main():
    print("=== 1. EXACT KLEIN-4 PERMUTATIONS & PUNCTURE-PAIR ACTION ===")
    pairs = {
        "H (0/1)": (frozenset({2, 3}), frozenset({4, 1})),
        "V (1/0)": (frozenset({1, 2}), frozenset({3, 4})),
        "D (1/1)": (frozenset({1, 3}), frozenset({2, 4})),
    }
    vecs = {"H (0/1)": (1, 0), "V (1/0)": (0, 1), "D (1/1)": (1, 1)}
    mut_vecs = {}
    for k in ("R_x", "R_y", "R_z"):
        p = zib_perm_of_mutate(k)
        actions = {nm: pair_action(p, pa, pb) for nm, (pa, pb) in pairs.items()}
        # The vector v such that sigma_v = p is the unique one that FIXES its own pair!
        fixed = [nm for nm, act in actions.items() if act == "FIX"]
        assert len(fixed) == 1
        mut_vecs[k] = vecs[fixed[0]]
        print(f"  {k}: {perm_str(p)} = sigma_{mut_vecs[k]} | "
              + " | ".join(f"{nm}: {act}" for nm, act in actions.items()))

    assert mut_vecs == {"R_x": (0, 1), "R_y": (1, 0), "R_z": (1, 1)}
    print("\n  ASSERTED: In hunt_lemma_d.py:")
    print("    R_x = (12)(34) = sigma_(0,1)  [FIXES V, SWAPS H & D]")
    print("    R_y = (23)(14) = sigma_(1,0)  [FIXES H, SWAPS V & D]")
    print("    R_z = (13)(24) = sigma_(1,1)  [FIXES D, SWAPS H & V]")

    # Verify oriented mutation table on f_1 b_n + f_2 d_n (s = 0/1, v_s = (1,0))
    # Rule: sigma_v preserves w pointwise iff v == v_w, else sends w -> -w (requires composing with r: f -> fbar).
    print("\n  Oriented mutation action R~_k on T = f1*b_n + f2*d_n (with f2 = f1bar):")
    for vw_name, vw in [("H", (1, 0)), ("V", (0, 1)), ("D", (1, 1))]:
        row = []
        for k in ("R_x", "R_y", "R_z"):
            vk = mut_vecs[k]
            swaps_h = (vk != (1, 0))
            flips_w = (vk != vw)
            # After swap (if swaps_h) and bar (if flips_w):
            # (f1, f1bar) -> swaps? (f1bar, f1) : (f1, f1bar) -> bars? (f1, f1bar) / (f1bar, f1)
            eff_swap = swaps_h ^ flips_w
            row.append(f"{k}:{'SWAP' if eff_swap else 'FIX '}(sw={int(swaps_h)},r={int(flips_w)})")
        print(f"    v_w = {vw_name} {vw}:  " + "  ".join(row))
    # Check exact predictions for H x V (v_w=D) and H x D (v_w=V):
    # v_w = D: R_x FIX, R_y SWAP, R_z SWAP
    # v_w = V: R_x SWAP, R_y SWAP, R_z FIX
    assert (mut_vecs["R_x"] != (1, 0)) ^ (mut_vecs["R_x"] != (1, 1)) is False
    assert (mut_vecs["R_y"] != (1, 0)) ^ (mut_vecs["R_y"] != (1, 1)) is True
    assert (mut_vecs["R_z"] != (1, 0)) ^ (mut_vecs["R_z"] != (1, 1)) is True
    assert (mut_vecs["R_x"] != (1, 0)) ^ (mut_vecs["R_x"] != (0, 1)) is True
    assert (mut_vecs["R_y"] != (1, 0)) ^ (mut_vecs["R_y"] != (0, 1)) is True
    assert (mut_vecs["R_z"] != (1, 0)) ^ (mut_vecs["R_z"] != (0, 1)) is False

    # === 2. LOAD PROBES AND TEST AGAINST P(2,-3) [V] AND P(2,-3)*v1 [D] ===
    print("\n=== 2. PROBES x P(2,-3)[V] vs P(2,-3)*v1[D] (exact diff + iso) ===")
    probes_list = json.load(open(TRACK_C / "probes.json"))["h_probes"]
    by_name = {}
    for p in probes_list:
        by_name.setdefault(p["name"], TanglePD(*p["tangle"]))

    p_names = [
        "rot90(B3P[1, -2, -2, -2])",
        "rot90(B3[1, 2, -1, 2, 1, -2, 1, -2])",
        "rot90(B3[2, -1, -1, 2, 2, 1, -2])",
    ]
    P2m3 = pretzel_tangle(2, -3)
    P2m3_v1 = vsum(P2m3, vtwist(1))
    assert P2m3.matching() == ("V", 0)
    assert P2m3_v1.matching() == ("D", 0)

    for pn in p_names:
        Tp = by_name[pn]
        assert Tp.matching() == ("H", 0)
        print(f"\n  PROBE: {pn} (cr={len(Tp.pd)})")
        for tn, Tt in [("P(2,-3)[V]", P2m3), ("P(2,-3)*v1[D]", P2m3_v1)]:
            res = {}
            for k in ("R_x", "R_y", "R_z"):
                nt, diff, iso = hfk_diff(Tp, Tt, k)
                res[k] = (nt, iso)
            print(f"    x {tn:14s}: {res}")
            # Assert the exact Klein-4 stabilizer prediction!
            if Tt.matching()[0] == "V":
                assert res["R_x"][0] == 0, f"Expected R_x=0 in HxV for {pn}"
            else:
                assert res["R_z"][0] == 0, f"Expected R_z=0 in HxD for {pn}"

        # Also check mutating the PROBE itself instead of target!
        for tn, Tt in [("P(2,-3)[V]", P2m3), ("P(2,-3)*v1[D]", P2m3_v1)]:
            res_p = {}
            for k in ("R_x", "R_y", "R_z"):
                nt, diff, iso = hfk_diff(Tt, Tp, k)
                res_p[k] = (nt, iso)
            print(f"    mut_probe x {tn:14s}: {res_p}")

    # === 3. CHECK RATIONAL CLOSURES OF THE 3 PROBES (V, D, H closures!) ===
    print("\n=== 3. RATIONAL CLOSURES OF PROBES (checking u-symmetry and rank) ===")
    closures = [
        ("1/0 (V)", (1, 0)),
        ("1/2 (V)", (1, 2)),
        ("-1/2 (V)", (-1, 2)),
        ("1/1 (D)", (1, 1)),
        ("-1/1 (D)", (-1, 1)),
        ("1/3 (D)", (1, 3)),
        ("-1/3 (D)", (-1, 3)),
        ("3/1 (D)", (3, 1)),
        ("-3/1 (D)", (-3, 1)),
    ]
    for pn in p_names:
        Tp = by_name[pn]
        print(f"\n  PROBE: {pn}")
        for cname, (p, q) in closures:
            rk, hl, nc = hfk_closure_summary(Tp, rational_tangle(p, q))
            if nc != 1:
                print(f"    Q({cname:8s}): {nc} components (skip)")
            else:
                # Check delta values present
                deltas = sorted({d for (_, d) in dict(hl)})
                sym = is_u_symmetric(hl)
                print(f"    Q({cname:8s}): rank={rk:3d}  u_sym={sym}  deltas={deltas}")
                if rk <= 40:
                    print(f"      hfk={hl}")

    print("\nALL ASSERTIONS PASSED.")


if __name__ == "__main__":
    main()
