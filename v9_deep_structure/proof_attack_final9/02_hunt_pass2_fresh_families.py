"""Pass 2 counterexample hunt for (t+1)^4 | D_delta(t):
Skips redundant T_b twists and directly tests FRESH probe families that Pass 1
never reached: P(2,-5), P(3,-5), P(2,-7), P(3,-4), P(3,-7), P(4,-5), B3a, B3b,
B4b (+ rot90) against T_16n197566, T_a, T_b (+ rot90) and braid/pretzel sums.
"""
from __future__ import annotations

import collections
import json
import sys
import time
from pathlib import Path

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = HERE / "hunt_pass2_results.json"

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
from test_t_ckmc import div_once, mult_at, parse_kht_morse, poly_vec

ZIB_WORDS = {
    "T_16n197566": ("r2.x1.x1.r3.y2.y2.x1.y0.y0.u1.x1.r2.y1.y3.y1.y3.u4.u0", 2),
    "T_a": ("r1.l3.y0.y2.y0.y2.y2.u1.l3.y2.x4.y2.x4.x4.u3.x1.u2", 2),
    "T_b": ("l1.r3.y2.x0.y2.y1.y1.y1.y2.y2.x0.u1.l2.x1.y3.y3.y2.y2.y2.x1.y3.y3.u4.u2", 2),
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


def build_targets() -> list[tuple[str, TanglePD]]:
    out: list[tuple[str, TanglePD]] = []
    for name, (word, nt) in ZIB_WORDS.items():
        base = parse_auto(word, nt)
        out.append((name, base))
        out.append((f"rot90({name})", rot90(base)))
    p2m3 = pretzel_tangle(2, -3)
    p2m5 = pretzel_tangle(2, -5)
    b3_a = b3_tangle([2, -1, -1, 2, 2, 1, -2], close_strand=0)
    b3_b = b3_tangle([1, 2, -1, 2, 1, -2, 1, -2], close_strand=0)
    b4_b = b4_capped_tangle([1, 2, -3, -1, 2, 2, -3, 1], cap_top=(0, 1), cap_bot=(2, 3))
    for nm, t in [
        ("vsum(P2m3,P2m5)", vsum(p2m3, p2m5)),
        ("hsum(P2m3,P2m5)", hsum(p2m3, p2m5)),
        ("vsum(B3a,B3b)", vsum(b3_a, b3_b)),
        ("hsum(B3a,B3b)", hsum(b3_a, b3_b)),
        ("vsum(B3b,P2m3)", vsum(b3_b, p2m3)),
        ("hsum(B3b,P2m3)", hsum(b3_b, p2m3)),
        ("vsum(B4b,P2m5)", vsum(b4_b, p2m5)),
        ("hsum(B4b,P2m5)", hsum(b4_b, p2m5)),
    ]:
        out.append((nm, t))
    return out


def build_fresh_probes() -> list[tuple[str, TanglePD]]:
    b3_a = b3_tangle([2, -1, -1, 2, 2, 1, -2], close_strand=0)
    b3_b = b3_tangle([1, 2, -1, 2, 1, -2, 1, -2], close_strand=0)
    b4_b = b4_capped_tangle([1, 2, -3, -1, 2, 2, -3, 1], cap_top=(0, 1), cap_bot=(2, 3))
    base = [
        ("P(2,-5)", pretzel_tangle(2, -5)),
        ("P(3,-5)", pretzel_tangle(3, -5)),
        ("P(2,-7)", pretzel_tangle(2, -7)),
        ("P(3,-4)", pretzel_tangle(3, -4)),
        ("P(3,-7)", pretzel_tangle(3, -7)),
        ("P(4,-5)", pretzel_tangle(4, -5)),
        ("B3a", b3_a),
        ("B3b", b3_b),
        ("B4b", b4_b),
    ]
    out = []
    for nm, t in base:
        out.append((nm, t))
        out.append((f"rot90({nm})", rot90(t)))
    return out


def eval_pair(name1: str, t1: TanglePD, name2: str, t2: TanglePD, kind: str, max_c: int = 28) -> dict:
    try:
        A = numerator_glue(t1, t2)
        B = numerator_glue(t1, t2.mutate(kind))
    except ValueError:
        return {"status": "bad_pd"}
    if len(A.link_components) != 1 or len(B.link_components) != 1:
        return {"status": "link"}
    A.backtrack(15)
    B.backtrack(15)
    A.simplify("global")
    B.simplify("global")
    sc = max(len(A.crossings), len(B.crossings))
    if sc > max_c:
        return {"status": "too_big", "c": [len(A.crossings), len(B.crossings)]}
    try:
        if A.exterior().is_isometric_to(B.exterior()):
            return {"status": "iso_same"}
    except Exception:
        pass
    t0 = time.time()
    try:
        a, _ = P.hfk_laurent(A)
        b, _ = P.hfk_laurent(B)
    except Exception as e:
        return {"status": f"hfk_err_{type(e).__name__}"}
    hfk_s = round(time.time() - t0, 2)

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

    slice_mults = {}
    slice_fixed = {}
    slice_Q = {}
    for d, cnt in sorted(per.items()):
        cv = poly_vec(cnt)
        if not cv:
            continue
        slice_mults[str(d)] = mult_at(cv, -1)
        sq, sfx = poly_div_q(cv)
        slice_fixed[str(d)] = sfx
        slice_Q[str(d)] = sq

    is_ce = (km1 < 4) or any(v < 4 for v in slice_mults.values())
    is_q_break = (q_fixed is False) or any(v is False for v in slice_fixed.values())
    res = {
        "status": "HIT",
        "label": f"{name1} | {name2}",
        "pair_type": f"{t1.matching()[0]}x{t2.matching()[0]}",
        "kind": kind,
        "simp_c": [len(A.crossings), len(B.crossings)],
        "hfk_s": hfk_s,
        "mult_t_plus_1": km1,
        "mult_t_minus_1": kp1,
        "delta_bad": delta_bad,
        "Q_fixed": q_fixed,
        "all_slices_fixed": all(v is True for v in slice_fixed.values()),
        "slice_mults": slice_mults,
        "slice_Q": slice_Q,
        "Q": q,
        "D": dv,
    }
    if is_ce or is_q_break:
        res["ANOMALY"] = "COUNTEREXAMPLE_POW4" if is_ce else "Q_SIGN_BREAK"
        res["pd_A"] = [list(c) for c in A.PD_code()]
        res["pd_B"] = [list(c) for c in B.PD_code()]
    return res


def main() -> None:
    t0 = time.time()
    targets = build_targets()
    probes = build_fresh_probes()
    print(f"Targets: {len(targets)}, Fresh probes: {len(probes)}", flush=True)

    stats = collections.Counter()
    hits = []
    anomalies = []
    seen_labels = set()
    budget_s = 150.0

    for n2, t2 in probes:
        for n1, t1 in targets:
            if time.time() - t0 > budget_s:
                break
            for kind in ("R_x", "R_y"):
                if time.time() - t0 > budget_s:
                    break
                r = eval_pair(n1, t1, n2, t2, kind, max_c=28)
                stats[r["status"]] += 1
                if r["status"] == "HIT":
                    hits.append(r)
                    tag = f" *** {r['ANOMALY']} ***" if "ANOMALY" in r else ""
                    print(
                        f"HIT {r['pair_type']} {r['kind']} c={r['simp_c']} "
                        f"mult={r['mult_t_plus_1']} slices={r['slice_mults']} "
                        f"Qfix={r['Q_fixed']}/{r['all_slices_fixed']} "
                        f"dbad={r['delta_bad']} {r['label']}{tag}",
                        flush=True,
                    )
                    if r["label"] not in seen_labels:
                        seen_labels.add(r["label"])
                        print(f"   Q={r['Q']}  slice_Q={r['slice_Q']}", flush=True)
                    if "ANOMALY" in r:
                        anomalies.append(r)
        if time.time() - t0 > budget_s:
            break

    elapsed = round(time.time() - t0, 2)
    summary = {
        "elapsed_s": elapsed,
        "stats": dict(stats),
        "total_hits": len(hits),
        "anomalies": len(anomalies),
        "mult_hist": dict(collections.Counter(h["mult_t_plus_1"] for h in hits)),
        "slice_mult_hist": dict(collections.Counter(v for h in hits for v in h["slice_mults"].values())),
        "q_fixed_hist": {str(k): v for k, v in collections.Counter((h["Q_fixed"], h["all_slices_fixed"]) for h in hits).items()},
        "pair_type_hist": dict(collections.Counter(h["pair_type"] for h in hits)),
        "anomaly_records": anomalies,
        "hits": hits,
    }
    OUT.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\nDONE in {elapsed}s", flush=True)
    print("stats:", dict(stats), flush=True)
    print("total_hits:", len(hits), "anomalies:", len(anomalies), flush=True)
    print("mult_hist:", summary["mult_hist"], flush=True)
    print("slice_mult_hist:", summary["slice_mult_hist"], flush=True)
    print("q_fixed_hist:", summary["q_fixed_hist"], flush=True)
    print("pair_type_hist:", summary["pair_type_hist"], flush=True)


if __name__ == "__main__":
    main()
