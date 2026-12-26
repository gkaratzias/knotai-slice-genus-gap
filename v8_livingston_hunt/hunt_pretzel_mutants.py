"""Follows Charles Livingston's exact hint:
1. Build 4- and 5-strand pretzel knots P(p1, ..., pk) via SnapPy RationalTangle.
   Permuting the twist parameters yields Conway mutant knots!
2. Compute exact HFK (g3, tau, nu, epsilon, total_rank, a0, #gradings, Msp).
3. Hunt for ANY mutant pair with:
     (a) dg3 > 0 AND |tau(K1)| < |tau(K2)|   [strong counterexample indicator!]
     (b) dg3 == 0 AND |tau(K1)| != |tau(K2)| [Livingston's pretzel phenomenon!]
     (c) dg3 > 0 AND |tau(K1)| > |tau(K2)|   [confirms monotonicity!]
"""
from __future__ import annotations

import itertools
import json
from pathlib import Path

import snappy

BASE = Path(__file__).resolve().parent
OUT = BASE / "results"
OUT.mkdir(parents=True, exist_ok=True)


def pretzel_link(params: tuple[int, ...]) -> snappy.Link:
    # Vertical twist box of p half-twists is RationalTangle(1, p); horizontal sum = pretzel!
    t = snappy.RationalTangle(1, params[0])
    for p in params[1:]:
        t = t + snappy.RationalTangle(1, p)
    return t.numerator_closure()


def hfk_stats(params: tuple[int, ...]) -> dict | None:
    try:
        L = pretzel_link(params)
        if len(L.link_components) != 1:
            return None
        L.simplify("global")
        h = L.knot_floer_homology()
        rk = h["ranks"]
        # TRUE knot_floer_homology key order: (alexander_grading, maslov_grading)
        a0 = sum(v for (a, m), v in rk.items() if int(a) == 0)
        ms = max(int(k[1]) for k in rk) - min(int(k[1]) for k in rk)
        return {
            "params": params,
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
        return None


def main():
    # Classic pretzel families that allow mutation (different |p_i| odd/even mixes)
    families = [
        (3, -5, 7, -3),
        (3, -5, 7, -9),
        (3, -3, 5, -7),
        (3, -5, 9, -7),
        (5, -3, 7, -9),
        (3, -7, 11, -5),
        (3, -5, 7, -11),
        (5, -7, 9, -3),
        (2, -3, 5, -7),
        (2, -5, 3, -7),
        (2, -3, 7, -5),
        (3, -5, 7, -3, 2),
        (3, -5, 7, -9, 2),
        (3, -5, 7, -3, 5),
        (3, -7, 5, -9, 3),
        (3, -5, 9, -7, 3),
        (5, -3, 7, -9, 2),
        (3, -5, 7, -9, -1),
        (3, -7, 9, -5, 1),
        (3, -5, 11, -7, -3),
    ]

    # Sanity check P(3, -5, 7) and P(3, -5, 7, -9)
    print("Sanity P(3, -5, 7):", hfk_stats((3, -5, 7)))

    strong_counter = []
    tau_diff_same_g3 = []
    dg3_pos_stats = []
    checked_pairs = 0

    for fam in families:
        # Distinct cyclic/reversal equivalence classes (avoid trivial mirror/rotation dupes)
        seen = set()
        uniq_perms = []
        for p in itertools.permutations(fam):
            # Canonical up to cyclic shift and reversal
            rots = [p[i:] + p[:i] for i in range(len(p))]
            revs = [r[::-1] for r in rots]
            canon = min(rots + revs)
            if canon not in seen:
                seen.add(canon)
                uniq_perms.append(canon)
        if len(uniq_perms) < 2:
            continue

        infos = []
        for p in uniq_perms[:12]:
            st = hfk_stats(p)
            if st is not None:
                infos.append(st)
        if len(infos) < 2:
            continue

        for i in range(len(infos)):
            for j in range(i + 1, len(infos)):
                a, b = infos[i], infos[j]
                checked_pairs += 1
                if a["g3"] == b["g3"]:
                    if a["abs_tau"] != b["abs_tau"] or a["tau"] != b["tau"]:
                        tau_diff_same_g3.append((a, b))
                else:
                    hi, lo = (a, b) if a["g3"] > b["g3"] else (b, a)
                    dg3 = hi["g3"] - lo["g3"]
                    dtau = hi["abs_tau"] - lo["abs_tau"]
                    da0 = hi["a0"] - lo["a0"]
                    dg3_pos_stats.append({
                        "hi": hi["params"], "lo": lo["params"],
                        "dg3": dg3, "dtau": dtau, "da0": da0,
                        "hi_tau": hi["tau"], "lo_tau": lo["tau"],
                        "same_rk": hi["total_rank"] == lo["total_rank"],
                    })
                    if dtau < 0:
                        strong_counter.append((hi, lo))

    print(f"\nChecked {checked_pairs} distinct pretzel mutant pairs across {len(families)} families")
    print(f"  dg3 > 0 pairs found:              {len(dg3_pos_stats)}")
    print(f"  dg3 > 0 AND d|tau| < 0 (COUNTER): {len(strong_counter)}")
    print(f"  dg3 == 0 AND tau differs:         {len(tau_diff_same_g3)}")

    if strong_counter:
        print("\n*** POTENTIAL COUNTEREXAMPLE (dg3>0, |tau| DROPS)! ***")
        for hi, lo in strong_counter[:10]:
            print(f"  {hi['params']} (g3={hi['g3']}, tau={hi['tau']}, a0={hi['a0']}) vs {lo['params']} (g3={lo['g3']}, tau={lo['tau']}, a0={lo['a0']})")

    if dg3_pos_stats:
        print("\nSample dg3 > 0 pretzel pairs:")
        for r in dg3_pos_stats[:12]:
            print(f"  {r['hi']} vs {r['lo']} | dg3=+{r['dg3']} | d|tau|={r['dtau']:+d} | da0={r['da0']:+d} | same_rk={r['same_rk']}")

    with open(OUT / "pretzel_hunt_results.json", "w", encoding="utf-8") as f:
        json.dump({
            "checked_pairs": checked_pairs,
            "dg3_pos_count": len(dg3_pos_stats),
            "strong_counter_count": len(strong_counter),
            "tau_diff_same_g3_count": len(tau_diff_same_g3),
            "dg3_pos_sample": dg3_pos_stats[:20],
        }, f, indent=2)
    print(f"\nSaved: {OUT / 'pretzel_hunt_results.json'}")


if __name__ == "__main__":
    main()
