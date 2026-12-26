"""Rigorous crossing-change and oriented-smoothing (band) searcher on the 19 prime knots
(<= 13 crossings) whose smooth slice genus g4(K) is uncertain in database_knotinfo 2026.12.16.

Exact theorems used:
  1. Single crossing change K -> K':  |g4(K) - g4(K')| <= 1.
     So for any [1,2] knot K, if K' is smoothly slice (g4(K') = 0) or the unknot,
     then g4(K) <= 1, hence g4(K) = 1 (PROVEN).
  2. Single oriented smoothing (1 saddle move) K -> L (2-component link):
     If L is the 2-component unlink, then K bounds a smooth ribbon disk in B^4,
     hence g4(K) = 0 (PROVEN).
  3. Unknot detection via Knot Floer Homology: total_rank(HFK(K')) == 1 iff K' is 0_1
     (Ozsvath-Szabo 2004).
"""
from __future__ import annotations

import json
import random
import re
from pathlib import Path

import snappy
from database_knotinfo import link_list

BASE = Path(__file__).resolve().parent
OUT = BASE / "results"
OUT.mkdir(parents=True, exist_ok=True)


def build_slice_lookup() -> dict[str, int]:
    """Map SnapPy-style knot name -> exact g4 from database_knotinfo."""
    lut = {"0_1": 0}
    for r in link_list():
        nm = str(r.get("name", "")).strip()
        g4 = str(r.get("smooth_four_genus", "")).strip()
        if re.fullmatch(r"\d+", g4) and nm not in ("", "Name", "name"):
            lut[nm] = int(g4)
            if "a_" in nm or "n_" in nm:
                lut[nm.replace("_", "")] = int(g4)
    return lut


def flip_crossing_pd(pd: list[tuple[int, int, int, int]], idx: int) -> list[tuple[int, int, int, int]]:
    """Switch over/under strand at crossing idx in a PD code: (a,b,c,d) -> (b,c,d,a)."""
    new_pd = list(pd)
    a, b, c, d = new_pd[idx]
    new_pd[idx] = (b, c, d, a)
    return new_pd


def smooth_crossing_pd(pd: list[tuple[int, int, int, int]], idx: int) -> tuple[list[tuple[int, int, int, int]], int]:
    """Perform the oriented smoothing at crossing idx by relabeling strands.

    In a standard oriented PD crossing (a,b,c,d), the over-strand goes b->d and
    under-strand goes a->c (or c->a). The two smoothings pair (a,b),(c,d) or (a,d),(b,c).
    We return both smoothings via caller helper; here we implement option 0: (a,b) & (c,d).
    """
    return _merge_smoothing(pd, idx, mode=0)


def _merge_smoothing(pd: list[tuple[int, int, int, int]], idx: int, mode: int):
    a, b, c, d = pd[idx]
    pairs = [(a, b), (c, d)] if mode == 0 else [(a, d), (b, c)]
    parent: dict[int, int] = {}

    def find(x):
        while parent.get(x, x) != x:
            parent[x] = parent.get(parent.get(x, x), parent.get(x, x))
            x = parent[x]
        return x

    def union(x, y):
        rx, ry = find(x), find(y)
        if rx != ry:
            parent[rx] = ry

    for x, y in pairs:
        union(x, y)

    rest = [tuple(find(v) for v in cr) for i, cr in enumerate(pd) if i != idx]
    return rest, len(pairs)


def identify_knot_g4(L: snappy.Link, slice_lut: dict[str, int]) -> tuple[str | None, int | None]:
    """Try to rigorously identify a 1-component link L and return (name, g4) if exact."""
    try:
        L_simp = L.copy()
        L_simp.simplify("global")
        if len(L_simp.crossings) == 0:
            return "0_1 (0-crossing diagram)", 0
    except Exception:
        L_simp = L

    try:
        M = L_simp.exterior()
        ids = M.identify()
        for m_id in ids:
            nm = m_id.name()
            # strip symmetry / mirror markers if any
            if nm in slice_lut:
                return nm, slice_lut[nm]
            if nm.startswith("K"):
                continue
    except Exception:
        pass

    # Fallback: check unknot via HFK for small simplified diagrams
    try:
        if len(L_simp.crossings) <= 13:
            hfk = L_simp.knot_floer_homology()
            if hfk.get("total_rank", 0) == 1:
                return "0_1 (HFK total_rank==1)", 0
    except Exception:
        pass
    return None, None


def is_2comp_unlink(pd_code: list[tuple[int, int, int, int]]) -> tuple[bool, str]:
    try:
        L = snappy.Link(pd_code)
        L.simplify("global")
        n_comp = len(L.link_components)
        if n_comp != 2:
            return False, f"n_comp={n_comp}"
        if len(L.crossings) == 0:
            return True, "0-crossing 2-comp unlink!"
    except Exception as e:
        return False, f"err:{e}"
    return False, f"crossings={len(L.crossings)}"


def search_knot(name: str, g4_range: str, slice_lut: dict[str, int], max_rand_diagrams: int = 8) -> dict:
    sn = name.replace("_", "")
    L0 = snappy.Link(sn)
    rng = random.Random(42)

    diagrams = [("base", L0.PD_code())]
    for k in range(max_rand_diagrams):
        try:
            Lk = L0.copy()
            Lk.backtrack(steps=rng.randint(2, 6), prob_type_1=0.1, prob_type_2=0.5)
            Lk.simplify("level")
            pd_k = Lk.PD_code()
            if len(pd_k) <= 18:
                diagrams.append((f"rand_{k}_c{len(pd_k)}", pd_k))
        except Exception:
            pass

    hits = []
    checked_neighbors = 0
    checked_smoothings = 0

    for d_label, pd in diagrams:
        # 1. Single crossing changes (proves g4(K) <= 1 if neighbor has g4 == 0!)
        for i in range(len(pd)):
            try:
                pd_flip = flip_crossing_pd(pd, i)
                Lf = snappy.Link(pd_flip)
                checked_neighbors += 1
                if len(Lf.link_components) != 1:
                    continue
                nm, g4_nb = identify_knot_g4(Lf, slice_lut)
                if g4_nb == 0:
                    hits.append({
                        "type": "1_crossing_change_to_slice",
                        "diagram": d_label,
                        "crossing_idx": i,
                        "neighbor": nm,
                        "neighbor_g4": 0,
                        "implies": "g4(K) <= 1",
                    })
                    if g4_range == "[1,2]":
                        return {"name": name, "range": g4_range, "PROVEN": True, "hits": hits,
                                "checked_neighbors": checked_neighbors, "checked_smoothings": checked_smoothings}
            except Exception:
                continue

        # 2. For [0,1] knots: single oriented smoothing -> 2-component unlink proves g4(K) == 0!
        if g4_range == "[0,1]":
            for i in range(len(pd)):
                for mode in (0, 1):
                    try:
                        pd_sm, _ = _merge_smoothing(pd, i, mode=mode)
                        checked_smoothings += 1
                        ok, info = is_2comp_unlink(pd_sm)
                        if ok:
                            hits.append({
                                "type": "1_band_smoothing_to_2comp_unlink",
                                "diagram": d_label,
                                "crossing_idx": i,
                                "mode": mode,
                                "info": info,
                                "implies": "g4(K) == 0 (smoothly slice / ribbon!)",
                            })
                            return {"name": name, "range": g4_range, "PROVEN": True, "hits": hits,
                                    "checked_neighbors": checked_neighbors, "checked_smoothings": checked_smoothings}
                    except Exception:
                        continue

    return {
        "name": name,
        "range": g4_range,
        "PROVEN": len(hits) > 0,
        "hits": hits,
        "checked_neighbors": checked_neighbors,
        "checked_smoothings": checked_smoothings,
    }


def main():
    slice_lut = build_slice_lookup()
    ks = [r for r in link_list() if r.get("name") not in (None, "", "Name", "name", "0_1")]
    unk = [(r["name"], str(r["smooth_four_genus"]).strip()) for r in ks
           if not re.fullmatch(r"\d+", str(r.get("smooth_four_genus", "")).strip())]

    print(f"Searching ALL {len(unk)} unsolved prime knots (<=13c) using SnapPy + HFK...")
    print(f"Exact KnotInfo slice lookup size: {len(slice_lut)} entries\n")

    results = []
    proven = []
    for nm, rng_str in unk:
        res = search_knot(nm, rng_str, slice_lut, max_rand_diagrams=8)
        results.append(res)
        status = "PROVEN!!" if res["PROVEN"] else "no hit"
        print(f"  {nm:10s} {rng_str:6s} | {status:8s} | flips={res['checked_neighbors']:4d} | smooth={res['checked_smoothings']:4d} | hits={len(res['hits'])}")
        if res["PROVEN"]:
            proven.append(res)
            print("    HIT:", res["hits"][0])

    out_path = OUT / "open_19_search_results.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump({"proven_count": len(proven), "results": results}, f, indent=2)
    print(f"\nDONE! Proven hits: {len(proven)}/{len(unk)} | Saved: {out_path}")


if __name__ == "__main__":
    main()
