"""Falsification test: Across ALL same-volume mutant pairs (<=13c) with exact g4 and Delta g3 > 0,
does Delta a0 < 0 / Delta #gradings > 0 / Delta g3 > 0 actually correlate with Delta g4 > 0,
or is it purely an algebraic artifact of increasing g3 while preserving HFK total_rank?
"""
from __future__ import annotations

import re
from collections import defaultdict

import snappy
from database_knotinfo import link_list
from scipy import stats


def main():
    ks = [r for r in link_list() if r.get("name") not in (None, "", "Name", "name", "0_1")]
    # Group exact-g4 hyperbolic knots by volume rounded to 5 decimals
    groups: dict[int, list[dict]] = defaultdict(list)
    for r in ks:
        g4s = str(r.get("smooth_four_genus", "")).strip()
        if not re.fullmatch(r"\d+", g4s):
            continue
        try:
            v = float(r["volume"])
            g3 = int(r["three_genus"])
            det = int(r["determinant"])
        except (ValueError, TypeError):
            continue
        if v <= 0:
            continue
        groups[round(v * 1e5)].append({
            "name": r["name"], "vol": v, "g4": int(g4s), "g3": g3, "det": det,
        })

    # Find pairs with exact same vol (tol 1e-5), same det, and g3_hi > g3_lo
    pairs = []
    for _, items in groups.items():
        if len(items) < 2:
            continue
        for i in range(len(items)):
            for j in range(i + 1, len(items)):
                a, b = items[i], items[j]
                if abs(a["vol"] - b["vol"]) > 1e-5 or a["det"] != b["det"]:
                    continue
                if a["g3"] == b["g3"]:
                    continue
                hi, lo = (a, b) if a["g3"] > b["g3"] else (b, a)
                pairs.append((hi, lo))

    print(f"Total same-volume, same-det mutant pairs with Delta g3 > 0 (exact g4): {len(pairs)}")

    # Compute HFK once per unique knot
    uniq = sorted({p[0]["name"] for p in pairs} | {p[1]["name"] for p in pairs})
    print(f"Unique knots to run HFK on: {len(uniq)}")
    hfk_cache: dict[str, tuple[int, int, int, int]] = {}
    for nm in uniq:
        try:
            L = snappy.Link(nm.replace("_", ""))
            h = L.knot_floer_homology()
            rk = h["ranks"]
            a0 = sum(v for (m, a), v in rk.items() if a == 0)
            ms = max(k[0] for k in rk) - min(k[0] for k in rk)
            hfk_cache[nm] = (int(h["total_rank"]), int(a0), int(len(rk)), int(ms))
        except Exception:
            continue

    dg4_pos, dg4_zero, dg4_neg = [], [], []
    for hi, lo in pairs:
        if hi["name"] not in hfk_cache or lo["name"] not in hfk_cache:
            continue
        rk_h, a0_h, gr_h, ms_h = hfk_cache[hi["name"]]
        rk_l, a0_l, gr_l, ms_l = hfk_cache[lo["name"]]
        if rk_h != rk_l:
            continue  # only keep true same-total-rank pairs (mutant signature!)
        rec = {
            "hi": hi["name"], "lo": lo["name"],
            "dg3": hi["g3"] - lo["g3"], "dg4": hi["g4"] - lo["g4"],
            "da0": a0_h - a0_l, "dgr": gr_h - gr_l, "dms": ms_h - ms_l,
        }
        if rec["dg4"] > 0:
            dg4_pos.append(rec)
        elif rec["dg4"] == 0:
            dg4_zero.append(rec)
        else:
            dg4_neg.append(rec)

    tot = len(dg4_pos) + len(dg4_zero) + len(dg4_neg)
    print(f"\nVerified same-vol, same-det, same-HFK-rank pairs with dg3 > 0: {tot}")
    print(f"  dg4 > 0  (higher g3 ALSO has higher g4, like Conway/KT!): {len(dg4_pos)} ({len(dg4_pos)/max(tot,1)*100:.1f}%)")
    print(f"  dg4 == 0 (higher g3 has SAME g4):                         {len(dg4_zero)} ({len(dg4_zero)/max(tot,1)*100:.1f}%)")
    print(f"  dg4 < 0  (higher g3 has LOWER g4):                        {len(dg4_neg)} ({len(dg4_neg)/max(tot,1)*100:.1f}%)")

    for lbl, lst in [("dg4 > 0", dg4_pos), ("dg4 == 0", dg4_zero), ("dg4 < 0", dg4_neg)]:
        if lst:
            n_neg_a0 = sum(1 for r in lst if r["da0"] < 0)
            n_pos_gr = sum(1 for r in lst if r["dgr"] > 0)
            mean_da0 = sum(r["da0"] for r in lst) / len(lst)
            print(f"  [{lbl:8s}] n={len(lst):3d} | da0<0: {n_neg_a0}/{len(lst)} ({n_neg_a0/len(lst)*100:5.1f}%) | mean(da0)={mean_da0:+.2f} | dgr>0: {n_pos_gr}/{len(lst)} ({n_pos_gr/len(lst)*100:5.1f}%)")

    if dg4_pos and dg4_zero:
        u_stat, p_val = stats.mannwhitneyu([r["da0"] for r in dg4_pos], [r["da0"] for r in dg4_zero])
        print(f"\nMann-Whitney U test on da0 (dg4>0 vs dg4==0): U={u_stat:.1f}, p={p_val:.4g}")
        print("\nSample dg4 > 0 pairs:")
        for r in dg4_pos[:12]:
            print(f"  {r['hi']:10s} vs {r['lo']:10s} | dg3=+{r['dg3']} | dg4=+{r['dg4']} | da0={r['da0']:+d} | dgr={r['dgr']:+d} | dms={r['dms']:+d}")


if __name__ == "__main__":
    main()
