"""Portable local re-verification of Claude's 760-pair D-tangle / V-D hunt.

Re-computes HFK directly from SnapPy diagrams simplified with "global"
(different diagram from the original "basic" search run), verifies:
  1. Exact (t+1)-multiplicity of D(t) for every unique pair.
  2. Zibrowius delta-graded invariance (0 violations).
  3. Detailed summary of the 5 smallest V-D candidate Case 3b pairs
     (including raw/simplified crossings, Seifert genus g3, det, and D(t)).
"""
import collections
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
LEMMA_D = os.path.normpath(os.path.join(HERE, "..", "lemma_d_hunt"))
sys.path.insert(0, LEMMA_D)
sys.dont_write_bytecode = True

import test_possibility_b as P
from hunt_lemma_d import TanglePD, numerator_glue


def mult_t_plus_1(diff):
    by_a = collections.Counter()
    for (a, _d), v in diff.items():
        by_a[a] += v
    if not by_a:
        return "D=0_but_delta_differs"
    lo, hi = min(by_a), max(by_a)
    c = [by_a[a] for a in range(lo, hi + 1)]
    while c and c[0] == 0:
        c.pop(0)
    while c and c[-1] == 0:
        c.pop()
    if not c:
        return "D=0_but_delta_differs"
    k = 0
    while len(c) > 1 and sum(v * (-1) ** i for i, v in enumerate(c)) == 0:
        q = [c[0]]
        for v in c[1:-1]:
            q.append(v - q[-1])
        assert q[-1] == c[-1], f"division remainder mismatch: {q[-1]} != {c[-1]}"
        c = q
        k += 1
    return k


def alex_diff_dict(diff):
    by_a = collections.Counter()
    for (a, _d), v in diff.items():
        by_a[a] += v
    return {a: v for a, v in sorted(by_a.items()) if v != 0}


def main():
    jsonl_path = os.path.join(HERE, "mutant_hits.jsonl")
    with open(jsonl_path, "r", encoding="utf-8") as f:
        hits = [json.loads(line) for line in f if line.strip()]

    uniq = {}
    for h in hits:
        key = json.dumps([h["kind"], h["t1"][1:], h["t2"][1:]])
        uniq[key] = h

    res = collections.Counter()
    delta_bad = 0
    mult_mismatch = 0
    polys = collections.defaultdict(set)
    t2_names = collections.defaultdict(set)
    vd_records = []

    total_u = len(uniq)
    for idx, h in enumerate(uniq.values(), 1):
        if idx % 50 == 0 or idx == total_u:
            print(f"[progress] {idx}/{total_u}", flush=True)
        t1 = TanglePD(*h["t1"][1:])
        t2 = TanglePD(*h["t2"][1:])
        A = numerator_glue(t1, t2)
        B = numerator_glue(t1.mutate(h["kind"]), t2)
        A.simplify("global")
        B.simplify("global")
        a, _ = P.hfk_laurent(A)
        b, _ = P.hfk_laurent(B)
        diff = {
            k: a.get(k, 0) - b.get(k, 0)
            for k in set(a) | set(b)
            if a.get(k, 0) != b.get(k, 0)
        }
        dl = collections.Counter()
        for (_al, d), v in diff.items():
            dl[d] += v
        if any(dl.values()):
            delta_bad += 1

        m = mult_t_plus_1(diff) if diff else "D=0_on_recompute"
        if m != h["mult"]:
            mult_mismatch += 1
        g = h["group"]
        res[(g, m)] += 1
        if diff:
            polys[g].add(tuple(sorted(diff.items())))
            t2_names[g].add(h["t2"][0])

        if g == "D VD":
            raw_c = len(h["t1"][1]) + len(h["t2"][1])
            simp_c = len(A.crossings)
            gA = max(al for (al, _d) in a)
            gB = max(al for (al, _d) in b)
            vd_records.append({
                "raw_crossings": raw_c,
                "simplified_crossings_A": simp_c,
                "simplified_crossings_B": len(B.crossings),
                "kind": h["kind"],
                "mult": m,
                "t1_name": h["t1"][0],
                "t2_name": h["t2"][0],
                "g3_A": gA,
                "g3_B": gB,
                "D_of_t": alex_diff_dict(diff),
            })

    vd_records.sort(key=lambda r: (r["raw_crossings"], r["simplified_crossings_A"], r["t1_name"]))
    summary = {
        "total_lines": len(hits),
        "unique_pairs": len(uniq),
        "delta_invariance_violations": delta_bad,
        "mult_mismatches_vs_original": mult_mismatch,
        "counts_by_group_and_mult": {f"{g} | mult={m}": v for (g, m), v in sorted(res.items(), key=str)},
        "distinct_diff_polys_by_group": {g: len(polys[g]) for g in sorted(polys)},
        "distinct_t2_names_by_group": {g: len(t2_names[g]) for g in sorted(t2_names)},
        "smallest_10_vd_pairs": vd_records[:10],
    }

    out_path = os.path.join(HERE, "verify_summary.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    print(f"total_lines={len(hits)} unique={len(uniq)} delta_bad={delta_bad} mult_mismatch={mult_mismatch}")
    for (g, m), v in sorted(res.items(), key=str):
        print(f"  ({g!r}, {m!r}): {v}")
    print("--- distinct diff polys / distinct T2 ---")
    for g in sorted(polys):
        print(f"  {g}: {len(polys[g])} polys, {len(t2_names[g])} T2s")
    print("--- 5 smallest V-D pairs ---")
    for r in vd_records[:5]:
        print(f"  raw={r['raw_crossings']} simp=({r['simplified_crossings_A']},{r['simplified_crossings_B']}) "
              f"{r['kind']} mult={r['mult']} g3=({r['g3_A']},{r['g3_B']}) "
              f"{r['t1_name']} | {r['t2_name']} | D={r['D_of_t']}")

    assert delta_bad == 0, f"Found {delta_bad} delta-invariance violations!"
    assert mult_mismatch == 0, f"Found {mult_mismatch} multiplicity mismatches!"
    assert all(m in (4, 6) for (_g, m) in res if isinstance(m, int)), "Found mult < 4!"


if __name__ == "__main__":
    main()
