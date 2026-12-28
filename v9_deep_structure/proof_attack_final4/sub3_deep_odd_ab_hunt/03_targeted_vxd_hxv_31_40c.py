"""Targeted VxD, HxD, HxV sweep at 30-42c using the proven highest-yield pairs.

Specifically tests:
  - hsum(T_16n197566, P2m3) (rk=453, V) in VxD and HxV
  - vsum(T_16n197566, P2m3) (rk=453, H) in HxD and HxV
  - T_b / T_b+h(+-1) / rot90(T_b)*v(+-1) paired with T_a, T_16n197566, tangle sums
  - T_CKMC / rot90(T_CKMC) paired with P2m3, P2m5, vsum(P2m3, P2m5) (30-46c after simp)
"""
from __future__ import annotations

import collections
import importlib.util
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


def rot90(T: TanglePD) -> TanglePD:
    sw, se, nw, ne = T.boundary
    return TanglePD([list(c) for c in T.pd], [nw, sw, ne, se])


def parse_auto(word: str, n_top_hint: int) -> TanglePD:
    for nt in (n_top_hint, 2, 1, 3):
        try:
            return parse_kht_morse(word, n_top=nt)
        except AssertionError:
            continue
    raise ValueError(word)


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


def eval_one(regime, name1, t1, name2, t2, kind, max_c=46):
    try:
        A = numerator_glue(t1, t2)
        B = numerator_glue(t1, t2.mutate(kind))
    except ValueError:
        return {"status": "bad_pd"}
    if len(A.link_components) != 1 or len(B.link_components) != 1:
        return {"status": "link"}
    A.backtrack(25)
    B.backtrack(25)
    A.simplify("global")
    B.simplify("global")
    if max(len(A.crossings), len(B.crossings)) > max_c:
        return {"status": "too_large", "c": [len(A.crossings), len(B.crossings)]}
    try:
        if A.exterior().is_isometric_to(B.exterior()):
            return {"status": "iso_same"}
    except Exception:
        pass
    t_h = time.time()
    try:
        a, _ = P.hfk_laurent(A)
        b, _ = P.hfk_laurent(B)
    except Exception as e:
        return {"status": f"hfk_err_{type(e).__name__}", "c": [len(A.crossings), len(B.crossings)]}
    hfk_s = round(time.time() - t_h, 2)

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
    slice_mults, slice_fixed = {}, {}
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
    t16 = parse_auto("r2.x1.x1.r3.y2.y2.x1.y0.y0.u1.x1.r2.y1.y3.y1.y3.u4.u0", 2)
    ta = parse_auto("r1.l3.y0.y2.y0.y2.y2.u1.l3.y2.x4.y2.x4.x4.u3.x1.u2", 2)
    tb = parse_auto("l1.r3.y2.x0.y2.y1.y1.y1.y2.y2.x0.u1.l2.x1.y3.y3.y2.y2.y2.x1.y3.y3.u4.u2", 2)
    tck = parse_auto(T_CKMC_RAW, 1)

    p2m3 = pretzel_tangle(2, -3)
    p2m5 = pretzel_tangle(2, -5)
    b3_b = b3_tangle([1, 2, -1, 2, 1, -2, 1, -2], close_strand=0)
    b4_b = b4_capped_tangle([1, 2, -3, -1, 2, 2, -3, 1], cap_top=(0, 1), cap_bot=(2, 3))

    v_t16_p23 = hsum(t16, p2m3)       # V, 17c, rk=453
    h_t16_p23 = vsum(t16, p2m3)       # H, 17c, rk=453
    d_p23_p25_p1 = vsum(vsum(p2m3, p2m5), vtwist(1))   # D, 13c, rk=39
    d_p23_p25_m1 = vsum(vsum(p2m3, p2m5), vtwist(-1))  # D, 13c, rk=33
    d_b3b_p23 = vsum(b3_b, p2m3)      # D, 13c, rk=19
    v_b4b_p25 = vsum(b4_b, p2m5)      # V, 15c, rk=21

    pairs = [
        # VxD high-rank (rk=453 or 143/155)
        ("VxD", "hsum(T_16n197566,P2m3)", v_t16_p23, "vsum(P2m3,P2m5)*v(1)", d_p23_p25_p1, ("R_x", "R_y")),
        ("VxD", "hsum(T_16n197566,P2m3)", v_t16_p23, "vsum(P2m3,P2m5)*v(-1)", d_p23_p25_m1, ("R_x", "R_y")),
        ("VxD", "hsum(T_16n197566,P2m3)", v_t16_p23, "vsum(B3b,P2m3)", d_b3b_p23, ("R_x", "R_y")),
        ("VxD", "T_b", tb, "T_a*v(-1)", vsum(ta, vtwist(-1)), ("R_x", "R_y")),
        ("VxD", "T_b", tb, "rot90(T_16n197566)*v(1)", vsum(rot90(t16), vtwist(1)), ("R_x", "R_y")),
        ("VxD", "T_b", tb, "rot90(T_16n197566)*v(-1)", vsum(rot90(t16), vtwist(-1)), ("R_x", "R_y")),
        ("VxD", "T_b", tb, "vsum(P2m3,P2m5)*v(1)", d_p23_p25_p1, ("R_x", "R_y")),
        ("VxD", "T_b+h(1)", hsum(tb, vtwist(1)), "vsum(P2m3,P2m5)*v(1)", d_p23_p25_p1, ("R_x", "R_y")),
        ("VxD", "T_b+h(-1)", hsum(tb, vtwist(-1)), "vsum(B3b,P2m3)", d_b3b_p23, ("R_x", "R_y")),
        # HxD >30c
        ("HxD", "rot90(T_b)*v(1)", vsum(rot90(tb), vtwist(1)), "T_a*v(-1)", vsum(ta, vtwist(-1)), ("R_x", "R_y")),
        ("HxD", "rot90(T_b)*v(1)", vsum(rot90(tb), vtwist(1)), "vsum(P2m3,P2m5)*v(1)", d_p23_p25_p1, ("R_x", "R_y")),
        ("HxD", "rot90(T_b)*v(-1)", vsum(rot90(tb), vtwist(-1)), "vsum(B3b,P2m3)", d_b3b_p23, ("R_x", "R_y")),
        ("HxD", "vsum(T_16n197566,P2m3)", h_t16_p23, "T_a*v(-1)", vsum(ta, vtwist(-1)), ("R_x", "R_y")),
        # HxV high-rank (rk=453, 143, 155)
        ("HxV", "vsum(T_16n197566,P2m3)", h_t16_p23, "vsum(B4b,P2m5)", v_b4b_p25, ("R_y", "R_z")),
        ("HxV", "rot90(T_b)", rot90(tb), "vsum(B4b,P2m5)", v_b4b_p25, ("R_y", "R_z")),
        ("HxV", "rot90(T_b)", rot90(tb), "T_a", ta, ("R_y", "R_z")),
        ("HxV", "rot90(T_b)", rot90(tb), "T_a+h(-1)", hsum(ta, vtwist(-1)), ("R_y", "R_z")),
        # T_CKMC (36c raw, simplifies strongly!)
        ("VxD", "T_CKMC", tck, "vsum(P2m3,P2m5)*v(1)", d_p23_p25_p1, ("R_x", "R_y")),
        ("HxD", "rot90(T_CKMC)", rot90(tck), "vsum(P2m3,P2m5)*v(1)", d_p23_p25_p1, ("R_x", "R_y")),
        ("HxV", "rot90(T_CKMC)", rot90(tck), "vsum(B4b,P2m5)", v_b4b_p25, ("R_y", "R_z")),
        ("VxD", "T_CKMC", tck, "T_a*v(1)", vsum(ta, vtwist(1)), ("R_x", "R_y")),
    ]

    stats = collections.Counter()
    hits = []
    for regime, n1, t1, n2, t2, kinds in pairs:
        if time.time() - t0 > 120:
            print("[Global 120s budget reached]", flush=True)
            break
        expected = f"{regime[0]}x{regime[2]}"
        actual = f"{t1.matching()[0]}x{t2.matching()[0]}"
        assert actual == expected, f"Matching mismatch for {n1}|{n2}: {actual} != {expected}"
        for kind in kinds:
            if time.time() - t0 > 120:
                break
            r = eval_one(regime, n1, t1, n2, t2, kind, max_c=46)
            stats[(regime, r["status"])] += 1
            if r["status"] == "HIT":
                hits.append(r)
                flag = "  <<<< MULT < 4!!" if r.get("COUNTEREXAMPLE") else ""
                print(
                    f"[HIT {regime}] {r['label']} ({kind}) raw={r['raw_c']} c={r['simp_c']} "
                    f"slices={r['n_slices']} mult={r['mult_t_plus_1']} dbad={r['delta_bad']} "
                    f"Qf={r['Q_fixed']} sfx={r['all_slices_fixed']} sm={r['slice_mults']} ({r['hfk_s']}s){flag}",
                    flush=True,
                )
            else:
                print(f"[{r['status']} {regime}] {n1} | {n2} ({kind}) c={r.get('c')} ({r.get('hfk_s', '')}s)", flush=True)

    out = {
        "elapsed_s": round(time.time() - t0, 2),
        "stats": {f"{k[0]}:{k[1]}": v for k, v in sorted(stats.items())},
        "total_hits": len(hits),
        "counterexamples_count": sum(1 for h in hits if h.get("COUNTEREXAMPLE")),
        "mult_hist": dict(collections.Counter(h["mult_t_plus_1"] for h in hits)),
        "slice_mult_hist": dict(collections.Counter(v for h in hits for v in h["slice_mults"].values())),
        "n_slices_hist": dict(collections.Counter(h["n_slices"] for h in hits)),
        "q_fixed_hist": dict(collections.Counter(str(h["Q_fixed"]) for h in hits)),
        "delta_bad_nonzero": sum(1 for h in hits if h["delta_bad"] > 0),
        "max_simp_c_seen": max((max(h["simp_c"]) for h in hits), default=0),
        "hits": hits,
    }
    out_path = HERE / "targeted_vxd_hxv_results.json"
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")

    print(f"\n=== SUMMARY ({out['elapsed_s']}s) ===")
    print("Stats:", out["stats"])
    print("Total HITs:", out["total_hits"])
    print("Counterexamples:", out["counterexamples_count"])
    print("mult_hist:", out["mult_hist"])
    print("slice_mult_hist:", out["slice_mult_hist"])
    print("n_slices_hist:", out["n_slices_hist"])
    print("q_fixed_hist:", out["q_fixed_hist"])
    print("delta_bad_nonzero:", out["delta_bad_nonzero"])
    print("max_simp_c_seen:", out["max_simp_c_seen"])

    assert out["total_hits"] >= 1, "Expected at least 1 HIT!"
    for h in hits:
        assert h["delta_bad"] == 0 or h.get("COUNTEREXAMPLE") is True
    print(f"Saved {out_path} with all asserts PASSED.")


if __name__ == "__main__":
    main()
