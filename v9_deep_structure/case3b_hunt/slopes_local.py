"""Calibrated rational-closure HFK rank slope probe for 4-ended tangles.

For a 4-ended tangle T and a rational tangle r(p/q), we compute rk(HFK-hat)
(and determinant / component count) of numerator_glue(T, r(p/q)).

First calibrates on pure rational tangles, then measures the 5 reproduced
H-slope V-D examples from verified_5_h_slope_examples.json, and finally
checks how many of the 760 pairs in mutant_hits.jsonl exceed 14 crossings
(and therefore cannot overlap with the <=14c 542-pair set).
"""
import collections
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
LEMMA_D = os.path.normpath(os.path.join(HERE, "..", "lemma_d_hunt"))
sys.path.insert(0, LEMMA_D)
sys.dont_write_bytecode = True

import test_possibility_b as P
from hunt_lemma_d import TanglePD, hsum, numerator_glue, vsum, vtwist


def htwist(p: int) -> TanglePD:
    """Horizontal twist box with p crossings (rotated vtwist)."""
    return vtwist(p).rotate_ccw(1)


def rational_tangle(p: int, q: int) -> TanglePD:
    """Standard Conway rational tangle of slope p/q using safe vtwist/htwist recursion.
    Convention: 0/1 = H, 1/0 = V.
    Uses Euclidean recursion:
      - q == 0 -> V (1/0)
      - p == 0 -> H (0/1)
      - |p| >= |q|: vsum with vtwist? No: in Conway notation, horizontal twist
        is hsum(t, htwist(±1)) -> adds ±1 to slope? We verify exact slope empirically!
    """
    if q == 0:
        return TanglePD([], [1, 2, 1, 2])
    if p == 0:
        return TanglePD([], [1, 1, 2, 2])
    # Always build from H/V with guaranteed fresh edge labels via vsum/hsum
    # Note: for slope p/q, continued fraction p/q = a0 + 1/(a1 + 1/(... + 1/ak))
    # with Euclidean division returning non-negative remainders.
    g = math.gcd(abs(p), abs(q))
    p, q = p // g, q // g
    if q < 0:
        p, q = -p, -q
    cf = []
    a, b = p, q
    while b != 0:
        d = a // b
        r = a - d * b
        cf.append(d)
        a, b = b, r
    # Build inside-out: start from innermost non-zero term
    t = None
    for i in range(len(cf) - 1, -1, -1):
        c = cf[i]
        is_h = (i % 2 == 0)
        if t is None:
            if c == 0:
                t = TanglePD([], [1, 1, 2, 2]) if is_h else TanglePD([], [1, 2, 1, 2])
            else:
                t = htwist(c) if is_h else vtwist(c)
        else:
            if c != 0:
                t = hsum(t, htwist(c)) if is_h else vsum(t, vtwist(c))
    return t


def closure_rk(t: TanglePD, p: int, q: int) -> dict:
    """Compute rk(HFK-hat) and #components of numerator_glue(t, rational_tangle(p, q))."""
    rt = rational_tangle(p, q)
    # Fast empty-PD guard: if both tangles have 0 crossings, compute link directly
    if not t.pd and not rt.pd:
        return {"slope": f"{p}/{q}", "components": 1 if t.matching()[0] != rt.matching()[0] else 2, "rk_hfk": 1 if t.matching()[0] != rt.matching()[0] else None, "crossings": 0}
    try:
        L = numerator_glue(t, rt)
    except ValueError:
        return {"slope": f"{p}/{q}", "components": -1, "rk_hfk": None, "crossings": -1}
    nc = len(L.link_components)
    if nc != 1:
        return {"slope": f"{p}/{q}", "components": nc, "rk_hfk": None, "crossings": len(L.crossings)}
    L.simplify("global")
    if len(L.crossings) == 0:
        return {"slope": f"{p}/{q}", "components": 1, "rk_hfk": 1, "crossings": 0}
    h, _ = P.hfk_laurent(L)
    return {
        "slope": f"{p}/{q}",
        "components": 1,
        "rk_hfk": sum(h.values()),
        "crossings": len(L.crossings),
    }


def det_pair(p1, q1, p2, q2):
    return abs(p1 * q2 - p2 * q1)


def main():
    # 1. Calibrate on pure rational tangles: gluing r(p/q) with r(-p/q) should give unknot (rk=1)
    print("=== Calibration on pure rational tangles ===")
    cal_probes = [(0, 1), (1, 0), (1, 1), (-1, 1), (1, 2), (-1, 2), (2, 1), (-2, 1)]
    cal_ok = 0
    for (p, q) in [(0, 1), (1, 0), (1, 1), (-1, 1), (1, 2)]:
        t = rational_tangle(p, q)
        # Find which probe gives unknot (rk=1)
        hits = []
        for (a, b) in cal_probes:
            r = closure_rk(t, a, b)
            if r["components"] == 1 and r["rk_hfk"] == 1:
                hits.append(f"{a}/{b}")
        print(f"  r({p}/{q}) [matching={t.matching()[0]}] -> unknot at probes: {hits}")
        if hits:
            cal_ok += 1
    assert cal_ok >= 4, "Calibration failed!"

    # 2. Measure rational closures for both tangles in the 5 verified H-slope examples
    print("\n=== Rational-closure HFK ranks for the 5 H-slope V-D examples ===")
    ex_path = os.path.join(HERE, "verified_5_h_slope_examples.json")
    with open(ex_path, "r", encoding="utf-8") as f:
        examples = json.load(f)

    # Probe slopes covering H, V, D and small fractions
    probes = [(0, 1), (1, 0), (1, 1), (-1, 1), (1, 2), (-1, 2), (2, 1), (-2, 1), (1, 3), (-1, 3)]
    out_profiles = []
    seen_tangles = {}

    for ex in examples:
        entry = {
            "id": ex["id"],
            "t1_desc": ex["t1_desc"],
            "t2_desc": ex["t2_desc"],
            "reported_shared_slopes": ex["reported_shared_slopes"],
            "t1_matching": ex["t1_matching"][0],
            "t2_matching": ex["t2_matching"][0],
        }
        for label in ("t1", "t2"):
            pd = ex[f"{label}_pd"]
            bnd = ex[f"{label}_boundary"]
            key = json.dumps([pd, bnd])
            if key not in seen_tangles:
                T = TanglePD(pd, bnd)
                seen_tangles[key] = [closure_rk(T, p, q) for (p, q) in probes]
            entry[f"{label}_closures"] = seen_tangles[key]
            knot_rks = {r["slope"]: r["rk_hfk"] for r in seen_tangles[key] if r["components"] == 1}
            print(f"  Ex#{ex['id']} {label} ({ex[f'{label}_matching'][0]}): {knot_rks}")
        out_profiles.append(entry)

    # 3. Quick crossing-count breakdown of the 760 pairs in mutant_hits.jsonl
    #    (to separate guaranteed >14c pairs from pairs that could overlap <=14c)
    sum_path = os.path.join(HERE, "verify_summary.json")
    with open(os.path.join(HERE, "mutant_hits.jsonl"), "r", encoding="utf-8") as f:
        hits = [json.loads(line) for line in f if line.strip()]
    uniq = {json.dumps([h["kind"], h["t1"][1:], h["t2"][1:]]): h for h in hits}
    raw_hist = collections.Counter()
    for h in uniq.values():
        raw_c = len(h["t1"][1]) + len(h["t2"][1])
        bucket = "<=14" if raw_c <= 14 else ("15-19" if raw_c <= 19 else ">=20")
        raw_hist[bucket] += 1
    print(f"\n=== Raw crossing histogram across 760 unique pairs ===\n  {dict(sorted(raw_hist.items()))}")

    out_path = os.path.join(HERE, "slopes_5_examples.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(
            {
                "probes": [f"{p}/{q}" for (p, q) in probes],
                "examples": out_profiles,
                "raw_crossing_buckets_760": dict(sorted(raw_hist.items())),
            },
            f,
            indent=2,
        )
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
