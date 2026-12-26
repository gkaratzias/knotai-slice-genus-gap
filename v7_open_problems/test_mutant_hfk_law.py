"""Falsification test: Across ALL same-volume mutant pairs (<=13c) with exact g4 and Delta g3 > 0,
does Delta a0 < 0 / Delta #gradings > 0 / Delta g3 > 0 actually correlate with Delta g4 > 0,
or is it purely an algebraic artifact of increasing g3 while preserving HFK total_rank?
"""
from __future__ import annotations

import re
from collections import defaultdict
from pathlib import Path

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
    hfk_cache: dict[str, tuple[int, int, int, int, int, int]] = {}
    for nm in uniq:
        try:
            L = snappy.Link(nm.replace("_", ""))
            h = L.knot_floer_homology()
            rk = h["ranks"]
            # TRUE knot_floer_homology key order: (alexander_grading, maslov_grading)
            a0 = sum(v for (a, m), v in rk.items() if int(a) == 0)
            m0 = sum(v for (a, m), v in rk.items() if int(m) == 0)
            a_span = max(int(k[0]) for k in rk) - min(int(k[0]) for k in rk)
            m_span = max(int(k[1]) for k in rk) - min(int(k[1]) for k in rk)
            hfk_cache[nm] = (int(h["total_rank"]), int(a0), int(m0), int(len(rk)), int(a_span), int(m_span))
        except Exception:
            continue

    dg4_pos, dg4_zero, dg4_neg = [], [], []
    for hi, lo in pairs:
        if hi["name"] not in hfk_cache or lo["name"] not in hfk_cache:
            continue
        rk_h, a0_h, m0_h, gr_h, as_h, ms_h = hfk_cache[hi["name"]]
        rk_l, a0_l, m0_l, gr_l, as_l, ms_l = hfk_cache[lo["name"]]
        if rk_h != rk_l:
            continue  # only keep true same-total-rank pairs (mutant signature!)
        rec = {
            "hi": hi["name"], "lo": lo["name"],
            "dg3": hi["g3"] - lo["g3"], "dg4": hi["g4"] - lo["g4"],
            "da0": a0_h - a0_l, "dm0": m0_h - m0_l,
            "dgr": gr_h - gr_l, "d_aspan": as_h - as_l, "d_mspan": ms_h - ms_l,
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
            n_neg_m0 = sum(1 for r in lst if r["dm0"] < 0)
            n_pos_gr = sum(1 for r in lst if r["dgr"] > 0)
            mean_da0 = sum(r["da0"] for r in lst) / len(lst)
            mean_dm0 = sum(r["dm0"] for r in lst) / len(lst)
            print(
                f"  [{lbl:8s}] n={len(lst):3d} | TRUE da0<0: {n_neg_a0}/{len(lst)} ({n_neg_a0/len(lst)*100:5.1f}%) mean={mean_da0:+.2f} "
                f"| TRUE dm0<0: {n_neg_m0}/{len(lst)} ({n_neg_m0/len(lst)*100:5.1f}%) mean={mean_dm0:+.2f} | dgr>0: {n_pos_gr}/{len(lst)}"
            )

    if dg4_pos and dg4_zero:
        u_a, p_a = stats.mannwhitneyu([r["da0"] for r in dg4_pos], [r["da0"] for r in dg4_zero])
        u_m, p_m = stats.mannwhitneyu([r["dm0"] for r in dg4_pos], [r["dm0"] for r in dg4_zero])
        print(f"\nMann-Whitney U test on TRUE da0 (A=0, dg4>0 vs dg4==0): U={u_a:.1f}, p={p_a:.4g}")
        print(f"Mann-Whitney U test on TRUE dm0 (M=0, dg4>0 vs dg4==0): U={u_m:.1f}, p={p_m:.4g}")
        print("\nAll dg4 > 0 pairs:")
        for r in dg4_pos:
            print(
                f"  {r['hi']:10s} vs {r['lo']:10s} | dg3=+{r['dg3']} | dg4=+{r['dg4']} "
                f"| da0={r['da0']:+d} | dm0={r['dm0']:+d} | dgr={r['dgr']:+d} | das={r['d_aspan']:+d} | dms={r['d_mspan']:+d}"
            )

        out_path = Path(__file__).resolve().parent / "results" / "mutant_hfk_law_corrected.json"
        out_path.parent.mkdir(parents=True, exist_ok=True)
        import json
        out_path.write_text(json.dumps({
            "total_pairs": tot,
            "dg4_pos_count": len(dg4_pos),
            "dg4_zero_count": len(dg4_zero),
            "dg4_neg_count": len(dg4_neg),
            "da0_mann_whitney_u": float(u_a),
            "da0_mann_whitney_p": float(p_a),
            "dm0_mann_whitney_u": float(u_m),
            "dm0_mann_whitney_p": float(p_m),
            "dg4_pos_pairs": dg4_pos,
            "dg4_zero_pairs": dg4_zero,
        }, indent=2), encoding="utf-8")
        print(f"\nSaved: {out_path}")


if __name__ == "__main__":
    main()
