"""Checks the exact bigraded HFK difference HFK(K1) - HFK(K2) across ALL 106
(dg3 > 0) mutant pairs in <=13c (both the 19 dg4 > 0 and the 87 dg4 == 0 pairs).
Tests whether the Conway/KT polynomial template
    (1 + u) * (t - t^-1)^2 * (t + 2 + t^-1)  [up to integer multiple & grading shift]
explains the 19 dg4 > 0 pairs!
"""
from __future__ import annotations

import json
from collections import Counter
from pathlib import Path

import snappy

CORR = Path(__file__).resolve().parents[1] / "v7_open_problems" / "results" / "mutant_hfk_law_corrected.json"
d = json.loads(CORR.read_text(encoding="utf-8"))


def alex_diff_vec(ra: dict, rb: dict) -> tuple[tuple[int, int], ...]:
    as_ = sorted({k[0] for k in ra} | {k[0] for k in rb})
    out = []
    for a in as_:
        dv = sum(v for (x, _), v in ra.items() if x == a) - sum(v for (x, _), v in rb.items() if x == a)
        if dv != 0:
            out.append((a, dv))
    return tuple(out)


def bigraded_pattern(ra: dict, rb: dict) -> tuple[tuple[int, int, int], ...]:
    keys = sorted(set(ra) | set(rb))
    diffs = [(a, m, ra.get((a, m), 0) - rb.get((a, m), 0)) for a, m in keys]
    diffs = [x for x in diffs if x[2] != 0]
    if not diffs:
        return ()
    min_m = min(x[1] for x in diffs)
    return tuple((a, m - min_m, dv) for a, m, dv in diffs)


def check_group(name: str, pairs: list[dict]) -> None:
    print(f"\n=== {name} (n={len(pairs)}) ===")
    alex_pats = Counter()
    bi_pats = Counter()
    da0_mod4 = Counter()
    for p in pairs:
        ha = snappy.Link(p["hi"].replace("_", "")).knot_floer_homology()
        hb = snappy.Link(p["lo"].replace("_", "")).knot_floer_homology()
        ra = {(int(a), int(m)): int(v) for (a, m), v in ha["ranks"].items()}
        rb = {(int(a), int(m)): int(v) for (a, m), v in hb["ranks"].items()}
        av = alex_diff_vec(ra, rb)
        bp = bigraded_pattern(ra, rb)
        alex_pats[av] += 1
        bi_pats[bp] += 1
        da0_mod4[p["da0"] % 4] += 1

    print(f"  da0 mod 4: {dict(da0_mod4)}")
    print(f"  Distinct Alexander-collapsed diff profiles: {len(alex_pats)}")
    for pat, cnt in alex_pats.most_common(8):
        vec_str = " ".join(f"{dv:+d}" for _, dv in pat)
        rng = f"[{pat[0][0]},{pat[-1][0]}]"
        print(f"    x{cnt:2d}  A in {rng:8s}: {vec_str}")
    print(f"  Distinct shift-normalized bigraded HFK diff shapes: {len(bi_pats)}")


def main() -> None:
    check_group("dg3 > 0, dg4 > 0 (Conway/KT type)", d["dg4_pos_pairs"])
    check_group("dg3 > 0, dg4 == 0", d["dg4_zero_pairs"])


if __name__ == "__main__":
    main()
