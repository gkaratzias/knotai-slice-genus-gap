"""Scans non-alternating 14-crossing prime knots in SnapPy's HTLinkExteriors census
to hunt for mutant pairs with Delta g3 > 0 and test whether Delta |tau| < 0 or Delta a0 > 0 occurs.
"""
from __future__ import annotations

import json
import time
from collections import defaultdict
from pathlib import Path

import snappy

BASE = Path(__file__).resolve().parent
OUT = BASE / "results"
OUT.mkdir(parents=True, exist_ok=True)


def main():
    t0 = time.time()
    ht = snappy.HTLinkExteriors(knots=True, crossings=14, alternating=False)
    print(f"Non-alternating 14-crossing knots in SnapPy census: {len(ht)}")

    limit = 20000  # fast scan (~15-30s) covering first 20k non-alternating 14c knots
    buckets: dict[int, list[tuple[str, float]]] = defaultdict(list)
    for i, M in enumerate(ht):
        if i >= limit:
            break
        try:
            v = float(M.volume())
            if v > 0.1:
                buckets[round(v * 1e4)].append((M.name(), v))
        except Exception:
            continue
        if (i + 1) % 5000 == 0:
            print(f"  indexed {i + 1}/{limit} volumes ({time.time() - t0:.1f}s)...")

    cand_groups = [g for g in buckets.values() if len(g) >= 2]
    print(f"Candidate same-volume buckets (tol ~1e-4): {len(cand_groups)} ({time.time() - t0:.1f}s)")

    # Compute HFK on knots in candidate buckets (cap to first 120 buckets for speed)
    hfk_cache: dict[str, dict] = {}
    pairs_dg3_pos = []
    tau_counters = []
    tau_same_g3_diff = []
    checked_pairs = 0

    for g in cand_groups[:150]:
        # Only verify tight pairs (|v1 - v2| < 1e-5)
        tight_names = set()
        for i in range(len(g)):
            for j in range(i + 1, len(g)):
                if abs(g[i][1] - g[j][1]) < 1e-5:
                    tight_names.add(g[i][0])
                    tight_names.add(g[j][0])
        if len(tight_names) < 2:
            continue

        for nm in tight_names:
            if nm not in hfk_cache:
                try:
                    L = snappy.Link(nm)
                    h = L.knot_floer_homology()
                    rk = h["ranks"]
                    # TRUE knot_floer_homology key order: (alexander_grading, maslov_grading)
                    a0 = sum(v for (a, m), v in rk.items() if int(a) == 0)
                    ms = max(int(k[1]) for k in rk) - min(int(k[1]) for k in rk)
                    hfk_cache[nm] = {
                        "g3": int(h["seifert_genus"]),
                        "tau": int(h["tau"]),
                        "abs_tau": abs(int(h["tau"])),
                        "nu": int(h["nu"]),
                        "eps": int(h["epsilon"]),
                        "total_rank": int(h["total_rank"]),
                        "a0": int(a0),
                        "ngr": int(len(rk)),
                        "msp": int(ms),
                    }
                except Exception:
                    continue

        names = [nm for nm in tight_names if nm in hfk_cache]
        for i in range(len(names)):
            for j in range(i + 1, len(names)):
                na, nb = names[i], names[j]
                ha, hb = hfk_cache[na], hfk_cache[nb]
                if ha["total_rank"] != hb["total_rank"]:
                    continue
                checked_pairs += 1
                if ha["g3"] == hb["g3"]:
                    if ha["abs_tau"] != hb["abs_tau"]:
                        tau_same_g3_diff.append((na, nb, ha, hb))
                else:
                    hi_n, hi = (na, ha) if ha["g3"] > hb["g3"] else (nb, hb)
                    lo_n, lo = (nb, hb) if ha["g3"] > hb["g3"] else (na, ha)
                    rec = {
                        "hi": hi_n, "lo": lo_n,
                        "dg3": hi["g3"] - lo["g3"],
                        "dtau": hi["abs_tau"] - lo["abs_tau"],
                        "da0": hi["a0"] - lo["a0"],
                        "dgr": hi["ngr"] - lo["ngr"],
                        "dms": hi["msp"] - lo["msp"],
                    }
                    pairs_dg3_pos.append(rec)
                    if rec["dtau"] < 0:
                        tau_counters.append(rec)

    n_pos = len(pairs_dg3_pos)
    n_neg_a0 = sum(1 for r in pairs_dg3_pos if r["da0"] < 0)
    mean_da0 = (sum(r["da0"] for r in pairs_dg3_pos) / n_pos) if n_pos else 0.0
    print(f"\n=== 14-Crossing Non-Alternating Census Hunt ({time.time() - t0:.1f}s) ===")
    print(f"  Verified same-vol, same-HFK-rank pairs: {checked_pairs}")
    print(f"  dg3 > 0 pairs:                          {n_pos}")
    if n_pos:
        print(f"    da0 < 0:                              {n_neg_a0}/{n_pos} ({n_neg_a0/n_pos*100:.1f}%) | mean(da0)={mean_da0:+.2f}")
    print(f"  dg3 > 0 AND d|tau| < 0 (CLUE!):         {len(tau_counters)}")
    print(f"  dg3 == 0 AND |tau| differs:             {len(tau_same_g3_diff)}")

    if tau_counters:
        print("\n*** INTERESTING: dg3 > 0 AND d|tau| < 0 ***")
        for r in tau_counters[:10]:
            print(" ", r)

    out_path = OUT / "census_14c_hunt.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump({
            "scanned_14c": limit,
            "checked_pairs": checked_pairs,
            "dg3_pos_count": n_pos,
            "da0_neg_count": n_neg_a0,
            "mean_da0": mean_da0,
            "tau_counter_count": len(tau_counters),
            "tau_same_g3_diff_count": len(tau_same_g3_diff),
            "sample_dg3_pos": pairs_dg3_pos[:15],
            "tau_counters": tau_counters,
        }, f, indent=2)
    print(f"Saved: {out_path}")


if __name__ == "__main__":
    main()
