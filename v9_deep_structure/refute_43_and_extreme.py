"""Skeptical Mathematical Refuter script:
1. Classify ALL 43/541 raw delta-graded mismatches in Zibrowius's theorem:
   - raw delta = M - A match
   - mirror match (A -> -A, M -> -M, delta -> -delta)
   - constant Maslov shift (delta -> delta + c)
   - mirror + constant shift (delta -> -delta + c)
   - genuine failure (if any!)
2. Re-compute per-delta-slice mult(t+1) and D(t) AFTER normalizing mirror/shift.
3. Check extreme Conway mutant cases:
   - any |dg3| >= 2 in <=14c datasets
   - non-zero tau pairs (incl. K14n20507/K14n20495) and K14n4056/K14n4179
   - the 24 14c dg3=0 pairs with mult(t+1) = 6
"""
from __future__ import annotations

import json
import time
from collections import Counter, defaultdict
from pathlib import Path

import snappy
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
C13 = ROOT / "v7_open_problems" / "results" / "mutant_hfk_law_corrected.json"
C14 = ROOT / "v8_livingston_hunt" / "results" / "census_14c_verified_mutants.json"
OUT = ROOT / "v9_deep_structure" / "results" / "refute_43_and_extreme.json"


def get_ranks(nm: str, cache: dict[str, tuple[dict, dict]]) -> tuple[dict, dict]:
    if nm not in cache:
        h = snappy.Link(nm.replace("_", "")).knot_floer_homology()
        rk = {(int(a), int(m)): int(v) for (a, m), v in h["ranks"].items()}
        cache[nm] = (rk, {k: h[k] for k in ("tau", "nu", "epsilon", "seifert_genus", "total_rank") if k in h})
    return cache[nm]


def delta_proj(ranks: dict, mirror: bool = False, shift: int = 0) -> dict[int, int]:
    out: dict[int, int] = {}
    for (a, m), v in ranks.items():
        if mirror:
            a, m = -a, -m
        d = (m - a) + shift
        out[d] = out.get(d, 0) + v
    return out


def delta_slice_diff(ra: dict, rb: dict, mirror_b: bool = False, shift_b: int = 0) -> dict:
    da: dict[tuple[int, int], int] = {}
    db: dict[tuple[int, int], int] = {}
    for (a, m), v in ra.items():
        da[(a, m - a)] = da.get((a, m - a), 0) + v
    for (a, m), v in rb.items():
        if mirror_b:
            a, m = -a, -m
        db[(a, (m - a) + shift_b)] = db.get((a, (m - a) + shift_b), 0) + v

    deltas = sorted({d for _, d in da} | {d for _, d in db})
    per_delta = {}
    row_sums = {}
    for d in deltas:
        as_ = sorted({a for a, dd in set(da) | set(db) if dd == d})
        diffs = {a: da.get((a, d), 0) - db.get((a, d), 0) for a in as_}
        row_sums[d] = sum(diffs.values())
        nz = {a: v for a, v in diffs.items() if v != 0}
        if nz:
            lo, hi = min(nz), max(nz)
            per_delta[d] = {
                "range": [lo, hi],
                "vec": [diffs.get(a, 0) for a in range(lo, hi + 1)],
                "mult_t_plus_1": mult_factor(nz, 1),
                "mult_t_minus_1": mult_factor(nz, -1),
            }
    return {"invariant": all(s == 0 for s in row_sums.values()), "per_delta": per_delta}


def mult_factor(coeffs_by_a: dict[int, int], root: int) -> int:
    # root = 1 tests (t + 1); root = -1 tests (t - 1)
    if not any(v != 0 for v in coeffs_by_a.values()):
        return 999
    min_a = min(a for a, v in coeffs_by_a.items() if v != 0)
    t = sp.Symbol("t")
    poly = sp.Poly(sum(v * t ** (a - min_a) for a, v in coeffs_by_a.items() if v != 0), t, domain="ZZ")
    q = sp.Poly(t + root, t, domain="ZZ")
    k = 0
    while True:
        quo, rem = sp.div(poly, q, domain="ZZ")
        if rem.is_zero:
            k += 1
            poly = quo
        else:
            return k


def d_poly_info(ra: dict, rb: dict, mirror_b: bool = False) -> dict:
    as_ = sorted({a for a, _ in ra} | {(-a if mirror_b else a) for a, _ in rb})
    diffs = {}
    for a in as_:
        va = sum(v for (x, _), v in ra.items() if x == a)
        vb = sum(v for (x, _), v in rb.items() if (-x if mirror_b else x) == a)
        if va - vb != 0:
            diffs[a] = va - vb
    if not diffs:
        return {"zero": True}
    lo, hi = min(diffs), max(diffs)
    return {
        "zero": False,
        "range": [lo, hi],
        "vec": [diffs.get(a, 0) for a in range(lo, hi + 1)],
        "mult_t_plus_1": mult_factor(diffs, 1),
        "mult_t_minus_1": mult_factor(diffs, -1),
    }


def classify_normalization(ra: dict, rb: dict) -> tuple[str, bool, int]:
    da = delta_proj(ra)
    db = delta_proj(rb)
    if da == db:
        return "exact", False, 0

    da_m = delta_proj(rb, mirror=True)
    if da == da_m:
        return "mirror", True, 0

    # Check pure shift
    a_items = sorted(da.items())
    b_items = sorted(db.items())
    if len(a_items) == len(b_items) and [v for _, v in a_items] == [v for _, v in b_items]:
        shifts = {ak - bk for (ak, _), (bk, _) in zip(a_items, b_items)}
        if len(shifts) == 1:
            return "shift", False, next(iter(shifts))

    # Check mirror + shift
    bm_items = sorted(da_m.items())
    if len(a_items) == len(bm_items) and [v for _, v in a_items] == [v for _, v in bm_items]:
        shifts = {ak - bk for (ak, _), (bk, _) in zip(a_items, bm_items)}
        if len(shifts) == 1:
            return "mirror+shift", True, next(iter(shifts))

    return "GENUINE_FAIL", False, 0


def main() -> None:
    t0 = time.time()
    c13 = json.loads(C13.read_text(encoding="utf-8"))
    c14 = json.loads(C14.read_text(encoding="utf-8"))

    # Check |dg3| distribution across all pairs in c13 and c14
    dg3_c13 = Counter(p["dg3"] for p in c13["dg4_pos_pairs"] + c13["dg4_zero_pairs"])
    dg3_c14 = Counter(p["dg3"] for p in c14["dg3_pos_pairs"])
    print(f"dg3 distribution in c13 (106 pairs): {dict(sorted(dg3_c13.items()))}")
    print(f"dg3 distribution in c14 dg3_pos (436 pairs incl genus-2): {dict(sorted(dg3_c14.items()))}")

    pairs_13 = [(p["hi"], p["lo"]) for p in c13["dg4_pos_pairs"] + c13["dg4_zero_pairs"]]
    pairs_14 = [(p["hi"], p["lo"]) for p in c14["dg3_pos_pairs"] if (p["hi"], p["lo"]) != ("K14n22185", "K14n22589")]
    all_conway = pairs_13 + pairs_14

    cache: dict[str, tuple[dict, dict]] = {}
    norm_counts = Counter()
    shift_vals = Counter()
    mismatches = []
    genuine_fails = []
    norm_slice_mults = Counter()
    norm_slice_vecs = Counter()
    d_poly_mults = Counter()
    tau_nonzero_pairs = []

    for na, nb in all_conway:
        ra, ma = get_ranks(na, cache)
        rb, mb = get_ranks(nb, cache)
        kind, mir, sh = classify_normalization(ra, rb)
        norm_counts[kind] += 1
        if sh != 0:
            shift_vals[(kind, sh)] += 1
        if kind != "exact":
            mismatches.append({
                "pair": [na, nb],
                "kind": kind,
                "mirror": mir,
                "shift": sh,
                "tau": [ma.get("tau"), mb.get("tau")],
                "nu": [ma.get("nu"), mb.get("nu")],
                "eps": [ma.get("epsilon"), mb.get("epsilon")],
                "da": dict(sorted(delta_proj(ra).items())),
                "db": dict(sorted(delta_proj(rb).items())),
            })
        if kind == "GENUINE_FAIL":
            genuine_fails.append([na, nb])

        ds = delta_slice_diff(ra, rb, mirror_b=mir, shift_b=sh)
        for d, info in ds["per_delta"].items():
            norm_slice_mults[info["mult_t_plus_1"]] += 1
            norm_slice_vecs[tuple(info["vec"])] += 1

        dp = d_poly_info(ra, rb, mirror_b=mir)
        if not dp["zero"]:
            d_poly_mults[dp["mult_t_plus_1"]] += 1

        if (ma.get("tau", 0) != 0) or (mb.get("tau", 0) != 0):
            tau_nonzero_pairs.append({
                "pair": [na, nb],
                "tau": [ma.get("tau"), mb.get("tau")],
                "kind": kind,
                "shift": sh,
                "mirror": mir,
                "d_mult": dp.get("mult_t_plus_1"),
            })

    print(f"\n=== 1. CLASSIFICATION OF ALL {len(all_conway)} CONWAY MUTANTS ===")
    print(f"  Normalization breakdown: {dict(norm_counts)}")
    print(f"  Shift values (kind, c):  {dict(shift_vals)}")
    print(f"  Genuine failures:        {len(genuine_fails)} {genuine_fails[:10]}")
    print(f"  First 5 non-exact pairs:")
    for item in mismatches[:5]:
        print(f"    {item['pair']} -> {item['kind']} (mir={item['mirror']}, shift={item['shift']}) tau={item['tau']}")
        print(f"      da={item['da']}")
        print(f"      db={item['db']}")

    print(f"\n=== 2. NORMALIZED ZIBROWIUS CHECK ===")
    ok_norm = len(all_conway) - len(genuine_fails)
    print(f"  Zibrowius invariant after mirror/shift normalization: {ok_norm} / {len(all_conway)}")
    print(f"  Normalized per-delta-slice mult(t+1): {dict(sorted(norm_slice_mults.items()))}")
    print(f"  Normalized distinct delta-slice vectors: {len(norm_slice_vecs)}")
    for vec, cnt in norm_slice_vecs.most_common(10):
        print(f"    x{cnt:4d} : {' '.join(f'{x:+d}' for x in vec)}")
    print(f"  Total D(t) mult(t+1) across nonzero D(t): {dict(sorted(d_poly_mults.items()))}")

    print(f"\n=== 3. NON-ZERO TAU CONWAY MUTANTS ===")
    print(f"  Total tau != 0 pairs: {len(tau_nonzero_pairs)}")
    tau_d_mults = Counter(x["d_mult"] for x in tau_nonzero_pairs if x["d_mult"] is not None)
    print(f"  D(t) mult(t+1) for tau != 0 pairs: {dict(sorted(tau_d_mults.items()))}")
    tau_norms = Counter(x["kind"] for x in tau_nonzero_pairs)
    print(f"  Normalization for tau != 0 pairs: {dict(tau_norms)}")

    # Specific extreme pairs
    extremes = {}
    for na, nb in [("K14n20507", "K14n20495"), ("K14n4056", "K14n4179"), ("K14n22185", "K14n22589")]:
        ra, ma = get_ranks(na, cache)
        rb, mb = get_ranks(nb, cache)
        kind, mir, sh = classify_normalization(ra, rb)
        ds = delta_slice_diff(ra, rb, mirror_b=mir, shift_b=sh)
        dp = d_poly_info(ra, rb, mirror_b=mir)
        extremes[f"{na}_vs_{nb}"] = {
            "kind": kind, "mirror": mir, "shift": sh,
            "meta_a": ma, "meta_b": mb,
            "d_poly": dp,
            "delta_diff": ds,
        }
        print(f"\n  Extreme: {na} vs {nb}: kind={kind} mir={mir} shift={sh} tau=({ma.get('tau')},{mb.get('tau')})")
        print(f"    D(t): {dp}")
        for d, info in sorted(ds["per_delta"].items()):
            print(f"    delta={d:+d} A in {info['range']} vec={info['vec']} mult(t+1)={info['mult_t_plus_1']}")

    # Check the 24 14c dg3=0 pairs with mult(t+1) = 6
    print("\n=== 4. SCANNING 14c dg3=0 FOR mult(t+1) == 6 PAIRS ===")
    ht = snappy.HTLinkExteriors(knots=True, crossings=14, alternating=False)
    buckets: dict[int, list[tuple[str, float]]] = defaultdict(list)
    for M in ht:
        if M.num_cusps() != 1:
            continue
        try:
            v = float(M.volume())
            if v > 0.1:
                buckets[round(v * 1e4)].append((M.name(), v))
        except Exception:
            continue

    def alex_key(ranks: dict) -> str:
        c: dict[int, int] = {}
        for (a, m), rk in ranks.items():
            c[a] = c.get(a, 0) + (1 if m % 2 == 0 else -1) * rk
        c = {a: v for a, v in c.items() if v != 0}
        if not c:
            return "0"
        if c[max(c)] < 0:
            c = {a: -v for a, v in c.items()}
        return "|".join(f"{a}:{c[a]}" for a in sorted(c))

    mult6_pairs = []
    dg3_0_nonzero = 0
    dg3_0_mults = Counter()
    dg3_0_zib = Counter()
    dg3_0_slice_mults = Counter()
    dg3_0_fail_pow4 = []
    hfk14_cache: dict[str, tuple[int, str, dict, int, int]] = {}

    for g in buckets.values():
        if len(g) < 2:
            continue
        tight = set()
        for i in range(len(g)):
            for j in range(i + 1, len(g)):
                if abs(g[i][1] - g[j][1]) < 1e-6:
                    tight.add(g[i][0])
                    tight.add(g[j][0])
        if len(tight) < 2:
            continue
        for nm in tight:
            if nm not in hfk14_cache:
                try:
                    h = snappy.Link(nm).knot_floer_homology()
                    rk = {(int(a), int(m)): int(v) for (a, m), v in h["ranks"].items()}
                    hfk14_cache[nm] = (int(h["total_rank"]), alex_key(rk), rk, int(h["seifert_genus"]), int(h.get("tau", 0)))
                except Exception:
                    hfk14_cache[nm] = (-1, "", {}, -1, 0)
        names = [nm for nm in tight if hfk14_cache[nm][0] > 0]
        for i in range(len(names)):
            for j in range(i + 1, len(names)):
                na, nb = names[i], names[j]
                rka, aa, ra, ga, ta = hfk14_cache[na]
                rkb, ab, rb, gb, tb = hfk14_cache[nb]
                if rka != rkb or aa != ab or ga != gb:
                    continue
                kind, mir, sh = classify_normalization(ra, rb)
                dp = d_poly_info(ra, rb, mirror_b=mir)
                if dp["zero"]:
                    continue
                dg3_0_nonzero += 1
                dg3_0_mults[dp["mult_t_plus_1"]] += 1
                dg3_0_zib[kind] += 1
                if dp["mult_t_plus_1"] < 4:
                    dg3_0_fail_pow4.append({"pair": [na, nb], "dp": dp, "kind": kind})
                ds = delta_slice_diff(ra, rb, mirror_b=mir, shift_b=sh)
                for d, info in ds["per_delta"].items():
                    dg3_0_slice_mults[info["mult_t_plus_1"]] += 1
                if dp["mult_t_plus_1"] >= 6:
                    mult6_pairs.append({
                        "pair": [na, nb],
                        "g3": ga,
                        "tau": [ta, tb],
                        "kind": kind,
                        "mirror": mir,
                        "shift": sh,
                        "d_poly": dp,
                        "delta_invariant": ds["invariant"],
                        "per_delta": {str(k): v for k, v in sorted(ds["per_delta"].items())},
                    })

    print(f"  14c dg3=0 nonzero D(t): {dg3_0_nonzero}")
    print(f"  14c dg3=0 D(t) mult(t+1): {dict(sorted(dg3_0_mults.items()))}")
    print(f"  14c dg3=0 fail pow4: {len(dg3_0_fail_pow4)}")
    print(f"  14c dg3=0 Zibrowius normalization: {dict(dg3_0_zib)}")
    print(f"  14c dg3=0 normalized per-delta-slice mult(t+1): {dict(sorted(dg3_0_slice_mults.items()))}")
    print(f"  Found {len(mult6_pairs)} pairs with mult(t+1) >= 6:")
    mult6_vecs = Counter(tuple(x["d_poly"]["vec"]) for x in mult6_pairs)
    for vec, cnt in mult6_vecs.most_common():
        print(f"    x{cnt:3d} : {' '.join(f'{v:+d}' for v in vec)}")
    print("  Sample 3 mult=6 pairs:")
    for item in mult6_pairs[:3]:
        print(f"    {item['pair']} g3={item['g3']} tau={item['tau']} kind={item['kind']} D_mult={item['d_poly']['mult_t_plus_1']}")
        print(f"      D(t): range={item['d_poly']['range']} vec={item['d_poly']['vec']}")
        for d, info in item["per_delta"].items():
            print(f"      delta={int(d):+d} range={info['range']} vec={info['vec']} mult(t+1)={info['mult_t_plus_1']}")

    elapsed = round(time.time() - t0, 1)
    summary = {
        "elapsed_s": elapsed,
        "conway_count": len(all_conway),
        "dg3_dist_c13": dict(sorted(dg3_c13.items())),
        "dg3_dist_c14_pos": dict(sorted(dg3_c14.items())),
        "norm_counts": dict(norm_counts),
        "shift_vals": {f"{k}_{s}": c for (k, s), c in shift_vals.items()},
        "genuine_fails": genuine_fails,
        "sample_mismatches": mismatches[:10],
        "norm_slice_mults": dict(sorted(norm_slice_mults.items())),
        "norm_distinct_slice_vectors": len(norm_slice_vecs),
        "norm_top_slice_vectors": [{"vec": list(v), "count": c} for v, c in norm_slice_vecs.most_common(12)],
        "d_poly_mults_541": dict(sorted(d_poly_mults.items())),
        "tau_nonzero_count": len(tau_nonzero_pairs),
        "tau_nonzero_d_mults": dict(sorted(tau_d_mults.items())),
        "tau_nonzero_norms": dict(tau_norms),
        "extremes": extremes,
        "c14_dg3_0": {
            "nonzero": dg3_0_nonzero,
            "d_mults": dict(sorted(dg3_0_mults.items())),
            "fail_pow4": dg3_0_fail_pow4,
            "zib_norms": dict(dg3_0_zib),
            "slice_mults": dict(sorted(dg3_0_slice_mults.items())),
            "mult6_count": len(mult6_pairs),
            "mult6_vecs": [{"vec": list(v), "count": c} for v, c in mult6_vecs.most_common()],
            "mult6_samples": mult6_pairs[:5],
            "mult6_all_pairs": [x["pair"] for x in mult6_pairs],
        },
    }
    OUT.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\nSaved: {OUT} ({elapsed}s)")


if __name__ == "__main__":
    main()
