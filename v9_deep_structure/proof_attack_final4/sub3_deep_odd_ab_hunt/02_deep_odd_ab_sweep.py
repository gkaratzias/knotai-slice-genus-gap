"""Deep targeted 30-46c v_s = v_w sweep for mult(t+1) = 2 in C(1) Case II.

Tests non-isometric Conway mutant pairs of two DISTINCT high-rank (rk >= 17)
asymmetric tangles across:
  1. V x D (v_w = H, s = 0/1)  -- prioritized
  2. H x D (v_w = V, s = 1/0)
  3. H x V (v_w = D, s = +-1/1)

For every non-isometric pair with D != 0:
  - Checks delta_bad (Zibrowius delta-invariance)
  - Checks exact mult(t+1) of D(t) AND every individual delta-slice D_delta(t)
  - Checks exact fixed-sign property of Q(t) = D(t) / ((t-1)^2 (t+1)^4)
  - On ANY hit with mult(t+1) < 4 (total or slice), logs full PD codes of A, B, t1, t2.
"""
from __future__ import annotations

import collections
import json
import sys
import time
from pathlib import Path

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "v9_deep_structure" / "lemma_d_hunt"))
sys.path.insert(0, str(ROOT / "v9_deep_structure" / "case3b_round2"))
sys.path.insert(0, str(ROOT / "v9_deep_structure" / "zibrowius_tests"))

import test_possibility_b as P
from hunt_lemma_d import (
    TanglePD,
    b3_tangle,
    b4_capped_tangle,
    hsum,
    numerator_glue,
    pretzel_tangle,
    vsum,
    vtwist,
)
from test_t_ckmc import T_CKMC_RAW, div_once, mult_at, parse_kht_morse, poly_vec

ZIB_WORDS = {
    "T_16n197566": ("r2.x1.x1.r3.y2.y2.x1.y0.y0.u1.x1.r2.y1.y3.y1.y3.u4.u0", 2),
    "T_a": ("r1.l3.y0.y2.y0.y2.y2.u1.l3.y2.x4.y2.x4.x4.u3.x1.u2", 2),
    "T_b": ("l1.r3.y2.x0.y2.y1.y1.y1.y2.y2.x0.u1.l2.x1.y3.y3.y2.y2.y2.x1.y3.y3.u4.u2", 2),
    "T_CKMC": (T_CKMC_RAW, 1),
}


def rot90(T: TanglePD) -> TanglePD:
    sw, se, nw, ne = T.boundary
    return TanglePD([list(c) for c in T.pd], [nw, sw, ne, se])


def parse_auto(word: str, n_top_hint: int) -> TanglePD:
    for nt in (n_top_hint, 2, 1, 3):
        try:
            return parse_kht_morse(word, n_top=nt)
        except AssertionError:
            continue
    raise ValueError(f"Could not parse {word}")


def base_family(name: str) -> str:
    """Identify the underlying base tangle family so we pair DISTINCT tangles."""
    for b in ("T_CKMC", "T_16n197566", "T_b", "T_a", "P2m3_P2m5", "B3b_P2m3", "B4b_P2m5", "B3a_B3b"):
        if b in name:
            return b
    return name


def build_high_rank_pools() -> dict[str, list[tuple[int, str, str, TanglePD]]]:
    """Curated high-rank (rk >= 17) asymmetric tangles grouped by matching H/V/D.

    Tuple: (verified_closure_rank, family, name, TanglePD)
    Ranks verified by 01_pool_audit.py.
    """
    t16 = parse_auto(*ZIB_WORDS["T_16n197566"])
    ta = parse_auto(*ZIB_WORDS["T_a"])
    tb = parse_auto(*ZIB_WORDS["T_b"])
    tck = parse_auto(*ZIB_WORDS["T_CKMC"])

    p2m3 = pretzel_tangle(2, -3)
    p2m5 = pretzel_tangle(2, -5)
    b3_a = b3_tangle([2, -1, -1, 2, 2, 1, -2], close_strand=0)
    b3_b = b3_tangle([1, 2, -1, 2, 1, -2, 1, -2], close_strand=0)
    b4_b = b4_capped_tangle([1, 2, -3, -1, 2, 2, -3, 1], cap_top=(0, 1), cap_bot=(2, 3))

    candidates = [
        # H-matching (rk >= 17)
        (155, "T_b", "rot90(T_b)*v(1)", vsum(rot90(tb), vtwist(1))),
        (143, "T_b", "rot90(T_b)", rot90(tb)),
        (131, "T_b", "rot90(T_b)*v(-1)", vsum(rot90(tb), vtwist(-1))),
        (83, "T_a", "rot90(T_a)*v(1)", vsum(rot90(ta), vtwist(1))),
        (79, "T_16n197566", "T_16n197566*v(-1)", vsum(t16, vtwist(-1))),
        (73, "T_16n197566", "T_16n197566*v(1)", vsum(t16, vtwist(1))),
        (41, "T_a", "rot90(T_a)", rot90(ta)),
        (17, "T_a", "rot90(T_a)*v(-1)", vsum(rot90(ta), vtwist(-1))),
        (453, "T_16n197566", "vsum(T_16n197566,P2m3)", vsum(t16, p2m3)),
        (27, "T_CKMC", "rot90(T_CKMC)", rot90(tck)),
        # V-matching (rk >= 17)
        (155, "T_b", "T_b+h(-1)", hsum(tb, vtwist(-1))),
        (143, "T_b", "T_b", tb),
        (131, "T_b", "T_b+h(1)", hsum(tb, vtwist(1))),
        (123, "T_a", "vsum(T_a,P2m5)", vsum(ta, p2m5)),
        (83, "T_a", "T_a+h(-1)", hsum(ta, vtwist(-1))),
        (79, "T_16n197566", "rot90(T_16n197566)+h(1)", hsum(rot90(t16), vtwist(1))),
        (73, "T_16n197566", "rot90(T_16n197566)+h(-1)", hsum(rot90(t16), vtwist(-1))),
        (41, "T_a", "T_a", ta),
        (17, "T_a", "T_a+h(1)", hsum(ta, vtwist(1))),
        (29, "B3a_B3b", "hsum(B3a,B3b)", hsum(b3_a, b3_b)),
        (21, "B4b_P2m5", "vsum(B4b,P2m5)", vsum(b4_b, p2m5)),
        (453, "T_16n197566", "hsum(T_16n197566,P2m3)", hsum(t16, p2m3)),
        (27, "T_CKMC", "T_CKMC", tck),
        # D-matching (rk >= 17)
        (155, "T_b", "T_b*v(-1)", vsum(tb, vtwist(-1))),
        (143, "T_b", "rot90(T_b)+h(1)", hsum(rot90(tb), vtwist(1))),
        (143, "T_b", "rot90(T_b)+h(-1)", hsum(rot90(tb), vtwist(-1))),
        (131, "T_b", "T_b*v(1)", vsum(tb, vtwist(1))),
        (83, "T_a", "T_a*v(-1)", vsum(ta, vtwist(-1))),
        (79, "T_16n197566", "rot90(T_16n197566)*v(1)", vsum(rot90(t16), vtwist(1))),
        (73, "T_16n197566", "rot90(T_16n197566)*v(-1)", vsum(rot90(t16), vtwist(-1))),
        (41, "T_a", "rot90(T_a)+h(1)", hsum(rot90(ta), vtwist(1))),
        (41, "T_a", "rot90(T_a)+h(-1)", hsum(rot90(ta), vtwist(-1))),
        (39, "P2m3_P2m5", "vsum(P2m3,P2m5)*v(1)", vsum(vsum(p2m3, p2m5), vtwist(1))),
        (33, "P2m3_P2m5", "vsum(P2m3,P2m5)*v(-1)", vsum(vsum(p2m3, p2m5), vtwist(-1))),
        (19, "B3b_P2m3", "vsum(B3b,P2m3)", vsum(b3_b, p2m3)),
        (17, "T_a", "T_a*v(1)", vsum(ta, vtwist(1))),
    ]

    pools: dict[str, list[tuple[int, str, str, TanglePD]]] = {"H": [], "V": [], "D": []}
    for rk, fam, name, t in candidates:
        assert rk >= 17, f"Expected rk >= 17 for {name}, got {rk}"
        m0 = t.matching()[0]
        pools[m0].append((rk, fam, name, t))

    for m0 in ("H", "V", "D"):
        assert len(pools[m0]) >= 8, f"Pool {m0} too small: {len(pools[m0])}"
    return pools


def poly_div_q(vec: list[int]) -> tuple[list[int] | None, bool | None]:
    if not vec:
        return None, None
    if mult_at(vec, -1) < 4 or mult_at(vec, 1) < 2:
        return None, False
    q = list(vec)
    for _ in range(4):
        q = div_once(q, -1)
    for _ in range(2):
        q = div_once(q, 1)
    if q[0] < 0:
        q = [-x for x in q]
    return q, all(x >= 0 for x in q)


def eval_pair(
    regime: str,
    name1: str,
    t1: TanglePD,
    name2: str,
    t2: TanglePD,
    kind: str,
    min_c: int = 30,
    max_c: int = 46,
) -> dict:
    try:
        A = numerator_glue(t1, t2)
        B = numerator_glue(t1, t2.mutate(kind))
    except ValueError:
        return {"status": "bad_pd"}
    if len(A.link_components) != 1 or len(B.link_components) != 1:
        return {"status": "link"}
    A.backtrack(20)
    B.backtrack(20)
    A.simplify("global")
    B.simplify("global")
    sc = max(len(A.crossings), len(B.crossings))
    if sc < min_c or sc > max_c:
        return {"status": "out_of_range_c", "c": [len(A.crossings), len(B.crossings)]}
    try:
        if A.exterior().is_isometric_to(B.exterior()):
            return {"status": "iso_same"}
    except Exception:
        pass
    t_hfk = time.time()
    try:
        a, _ = P.hfk_laurent(A)
        b, _ = P.hfk_laurent(B)
    except Exception as e:
        return {"status": f"hfk_err_{type(e).__name__}", "c": [len(A.crossings), len(B.crossings)]}
    hfk_s = round(time.time() - t_hfk, 2)

    per = collections.defaultdict(collections.Counter)
    tot = collections.Counter()
    dl = collections.Counter()
    for k in set(a) | set(b):
        v = a.get(k, 0) - b.get(k, 0)
        if v:
            per[k[1]][k[0]] += v
            tot[k[0]] += v
            dl[k[1]] += v
    if not tot and not any(dl.values()):
        return {"status": "D_eq_0", "c": [len(A.crossings), len(B.crossings)], "hfk_s": hfk_s}

    dv = poly_vec(tot)
    km1 = mult_at(dv, -1)
    kp1 = mult_at(dv, 1)
    delta_bad = sum(1 for v in dl.values() if v != 0)
    q, q_fixed = poly_div_q(dv)

    slice_mults: dict[str, int] = {}
    slice_fixed: dict[str, bool | None] = {}
    for d, cnt in sorted(per.items()):
        cv = poly_vec(cnt)
        if not cv:
            continue
        slice_mults[str(d)] = mult_at(cv, -1)
        _, sfx = poly_div_q(cv)
        slice_fixed[str(d)] = sfx

    res = {
        "status": "HIT",
        "regime": regime,
        "label": f"{name1} | {name2}",
        "pair_type": f"{t1.matching()[0]}x{t2.matching()[0]}",
        "kind": kind,
        "raw_c": [len(t1.pd), len(t2.pd)],
        "simp_c": [len(A.crossings), len(B.crossings)],
        "hfk_s": hfk_s,
        "n_slices": len(slice_mults),
        "mult_t_plus_1": km1,
        "mult_t_minus_1": kp1,
        "delta_bad": delta_bad,
        "Q_fixed": q_fixed,
        "all_slices_fixed": all(v is True for v in slice_fixed.values()),
        "slice_mults": slice_mults,
        "slice_fixed": slice_fixed,
        "Q": q,
        "D": dv,
    }
    if km1 < 4 or any(v < 4 for v in slice_mults.values()):
        res["COUNTEREXAMPLE"] = True
        res["pd_A"] = [list(c) for c in A.PD_code()]
        res["pd_B"] = [list(c) for c in B.PD_code()]
        res["t1_pd"] = [list(c) for c in t1.pd]
        res["t1_boundary"] = list(t1.boundary)
        res["t2_pd"] = [list(c) for c in t2.pd]
        res["t2_boundary"] = list(t2.boundary)
    return res


def main():
    t0 = time.time()
    pools = build_high_rank_pools()
    print("Pools loaded (all rk >= 17):", {m: len(v) for m, v in pools.items()}, flush=True)

    regimes = [
        ("VxD", "V", "D", 75),
        ("HxD", "H", "D", 45),
        ("HxV", "H", "V", 45),
    ]

    stats = collections.Counter()
    hits = []
    counterexamples = []

    for regime, m1, m2, budget_s in regimes:
        t_reg = time.time()
        print(f"\n=== Regime {regime} (budget={budget_s}s, simp_c in [30, 46]) ===", flush=True)
        # Build candidate distinct pairs sorted by raw_c ascending (30..46 first!)
        # then by minimum rank descending.
        pair_list = []
        for rk1, fam1, n1, t1 in pools[m1]:
            for rk2, fam2, n2, t2 in pools[m2]:
                if fam1 == fam2:
                    continue
                raw_sum = len(t1.pd) + len(t2.pd)
                if raw_sum < 30 or raw_sum > 49:
                    continue
                # Prioritize 30-36c high-rank distinct pairs first, then 37-46c
                bucket = 0 if raw_sum <= 36 else 1
                pair_list.append((bucket, raw_sum, -(rk1 + rk2), rk1, rk2, n1, t1, n2, t2))
        pair_list.sort(key=lambda x: (x[0], x[1], x[2]))
        print(f"  Candidate distinct pairs in {regime}: {len(pair_list)}", flush=True)

        seen_hits_in_pair = 0
        for bucket, raw_sum, _, rk1, rk2, n1, t1, n2, t2 in pair_list:
            if time.time() - t_reg > budget_s:
                print(f"  [{regime} budget {budget_s}s reached]", flush=True)
                break
            # Check all 3 mutations R_x, R_y, R_z
            for kind in ("R_x", "R_y", "R_z"):
                if time.time() - t_reg > budget_s:
                    break
                r = eval_pair(regime, n1, t1, n2, t2, kind, min_c=30, max_c=46)
                stats[(regime, r["status"])] += 1
                if r["status"] == "HIT":
                    r["rk1"] = rk1
                    r["rk2"] = rk2
                    hits.append(r)
                    seen_hits_in_pair += 1
                    flag = ""
                    if r.get("COUNTEREXAMPLE"):
                        counterexamples.append(r)
                        flag = "  <<<<<<<<<< MULT < 4 COUNTEREXAMPLE!!"
                    print(
                        f"[HIT {regime}] {r['label']} ({kind}) c={r['simp_c']} rk=({rk1},{rk2}) "
                        f"slices={r['n_slices']} mult={r['mult_t_plus_1']} dbad={r['delta_bad']} "
                        f"Qf={r['Q_fixed']} sfx={r['all_slices_fixed']} sm={r['slice_mults']} "
                        f"({r['hfk_s']}s){flag}",
                        flush=True,
                    )
        print(f"  {regime} finished in {round(time.time() - t_reg, 2)}s, hits={seen_hits_in_pair}", flush=True)

    # Distributions
    dist_tuples = collections.Counter(
        (h["n_slices"], h["mult_t_plus_1"], h["Q_fixed"], max(h["simp_c"])) for h in hits
    )
    out = {
        "elapsed_s": round(time.time() - t0, 2),
        "pools": {m: [(rk, fam, n, len(t.pd)) for rk, fam, n, t in v] for m, v in pools.items()},
        "stats": {f"{k[0]}:{k[1]}": v for k, v in sorted(stats.items())},
        "total_hits": len(hits),
        "counterexamples_count": len(counterexamples),
        "mult_hist": dict(collections.Counter(h["mult_t_plus_1"] for h in hits)),
        "slice_mult_hist": dict(collections.Counter(v for h in hits for v in h["slice_mults"].values())),
        "n_slices_hist": dict(collections.Counter(h["n_slices"] for h in hits)),
        "q_fixed_hist": dict(collections.Counter(str(h["Q_fixed"]) for h in hits)),
        "all_slices_fixed_hist": dict(collections.Counter(str(h["all_slices_fixed"]) for h in hits)),
        "delta_bad_nonzero": sum(1 for h in hits if h["delta_bad"] > 0),
        "max_simp_c_seen": max((max(h["simp_c"]) for h in hits), default=0),
        "dist_slices_mult_qfixed_maxc": [
            {"n_slices": k[0], "mult": k[1], "Q_fixed": k[2], "max_c": k[3], "count": v}
            for k, v in sorted(dist_tuples.items())
        ],
        "hits": hits,
    }
    out_path = HERE / "deep_odd_ab_results.json"
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")

    print(f"\n=== SUMMARY ({out['elapsed_s']}s) ===")
    print("Stats:", out["stats"])
    print("Total HITs:", out["total_hits"])
    print("Counterexamples (mult < 4):", out["counterexamples_count"])
    print("mult(t+1) hist:", out["mult_hist"])
    print("slice mult(t+1) hist:", out["slice_mult_hist"])
    print("n_slices hist:", out["n_slices_hist"])
    print("Q_fixed hist:", out["q_fixed_hist"])
    print("all_slices_fixed hist:", out["all_slices_fixed_hist"])
    print("delta_bad > 0:", out["delta_bad_nonzero"])
    print("max_simp_c_seen:", out["max_simp_c_seen"])

    # Real assertions (never fail on a genuine mathematical counterexample — assert integrity!)
    assert out["total_hits"] >= 1, "Expected at least 1 HIT in 30-46c v_s=v_w sweep!"
    for h in hits:
        assert h["simp_c"][0] >= 30 or h["simp_c"][1] >= 30
        assert max(h["simp_c"]) <= 46
        assert h["rk1"] >= 17 and h["rk2"] >= 17
        assert h["delta_bad"] == 0 or h.get("COUNTEREXAMPLE") is True
    print(f"Saved {out_path} with all integrity asserts PASSED.")


if __name__ == "__main__":
    main()
