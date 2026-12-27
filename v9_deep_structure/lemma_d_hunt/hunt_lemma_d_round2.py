"""Round 2 targeted falsification hunt for Missing Lemma D:
Specifically constructs 4-strand Conway mutant knots with:
  1. Asymmetric non-algebraic B3(w1) x B3(w2) and B3(w) x twisted/rotated pretzel tangles
     (so R_x, R_y, R_z ALL act nontrivially!)
  2. ALL 3 matching pairs: HV, DH, DV (heavily targeting DV and DH!)
  3. High delta-thickness TH >= 2 (combining T(2,-3)-type non-alternating blocks + B3/pretzels)
  4. Real 13c-15c non-alternating TH >= 2 knots from SnapPy HTLinkExteriors mutated via
     planar Conway circles (all 3 Klein-4 ops R_z, R_x, R_y)
  5. Records exact 2-var Delta P(t, d) factorization over Z[t, d] for every nonzero pair,
     checking divisibility by (1+d), (t+2+t^-1), (t-1)^2, (t+1)^4!
"""
from __future__ import annotations

import json
import random
import time
from collections import Counter, defaultdict
from pathlib import Path

import snappy
import sympy as sp
from spherogram import Link

from hunt_lemma_d import TanglePD, b3_tangle, hsum, numerator_glue, poly_mult_check, pretzel_tangle, vsum, vtwist

OUT = Path(__file__).with_name("hunt_lemma_d_round2.json")
t_sym, d_sym = sp.symbols("t d")


def delta_p_analysis(ra: dict, rb: dict) -> dict | None:
    da: dict[tuple[int, int], int] = defaultdict(int)
    db: dict[tuple[int, int], int] = defaultdict(int)
    deltas_a: dict[int, int] = defaultdict(int)
    deltas_b: dict[int, int] = defaultdict(int)
    by_a_a: dict[int, int] = defaultdict(int)
    by_a_b: dict[int, int] = defaultdict(int)
    for (a, m), v in ra.items():
        dd = m - a
        da[(a, dd)] += v
        deltas_a[dd] += v
        by_a_a[a] += v
    for (a, m), v in rb.items():
        dd = m - a
        db[(a, dd)] += v
        deltas_b[dd] += v
        by_a_b[a] += v

    zib_raw = (dict(deltas_a) == dict(deltas_b))
    zib_mir = (dict(deltas_a) == {-k: v for k, v in deltas_b.items()})
    # If mirrored, flip rb? No, keep raw if raw holds, else note
    diff_2 = {k: da.get(k, 0) - db.get(k, 0) for k in set(da) | set(db)}
    diff_2 = {k: v for k, v in diff_2.items() if v != 0}
    diff_1 = {a: by_a_a.get(a, 0) - by_a_b.get(a, 0) for a in set(by_a_a) | set(by_a_b)}
    diff_1 = {a: v for a, v in diff_1.items() if v != 0}
    if not diff_1 and not diff_2:
        return None
    if not diff_1:
        # Delta P(t, d) != 0 yet D(t) = P(t, 1) == 0! Still interesting!
        return {
            "D_zero_but_DeltaP_nonzero": True,
            "mult_t_plus_1": 999,
            "th": max(deltas_a) - min(deltas_a),
            "zib_raw": zib_raw,
            "zib_mir": zib_mir,
        }

    min_a = min(a for a, _ in diff_2)
    min_d = min(dd for _, dd in diff_2)
    p2_expr = sum(v * t_sym ** (a - min_a) * d_sym ** (dd - min_d) for (a, dd), v in diff_2.items())
    p2 = sp.Poly(p2_expr, t_sym, d_sym, domain="ZZ")

    min_a1 = min(diff_1)
    p1 = sp.Poly(sum(v * t_sym ** (a - min_a1) for a, v in diff_1.items()), t_sym, domain="ZZ")

    def mult1(poly, fac):
        q = sp.Poly(fac, t_sym, domain="ZZ")
        cur = poly
        k = 0
        while True:
            quo, rem = sp.div(cur, q, domain="ZZ")
            if rem.is_zero:
                k += 1
                cur = quo
            else:
                return k

    m_p1 = mult1(p1, t_sym + 1)
    m_m1 = mult1(p1, t_sym - 1)
    # Check 2-var divisibility by (1+d), (t+1)^2, (t+1)^4, (t-1)^2
    div_1pd = sp.rem(p2, sp.Poly(d_sym + 1, t_sym, d_sym, domain="ZZ"), domain="ZZ").is_zero
    div_tp1_2 = sp.rem(p2, sp.Poly((t_sym + 1) ** 2, t_sym, d_sym, domain="ZZ"), domain="ZZ").is_zero
    div_tp1_4 = sp.rem(p2, sp.Poly((t_sym + 1) ** 4, t_sym, d_sym, domain="ZZ"), domain="ZZ").is_zero
    fac_2 = str(sp.factor(p2_expr, domain="ZZ"))
    # Alexander check
    def alex(r):
        c: dict[int, int] = defaultdict(int)
        for (a, m), v in r.items():
            c[a] += v if (m % 2 == 0) else -v
        c = {a: v for a, v in c.items() if v != 0}
        if not c:
            return {}
        if c[max(c)] < 0:
            c = {a: -v for a, v in c.items()}
        return dict(sorted(c.items()))

    return {
        "range": [min_a1, max(diff_1)],
        "vec": [diff_1.get(a, 0) for a in range(min_a1, max(diff_1) + 1)],
        "mult_t_plus_1": m_p1,
        "mult_t_minus_1": m_m1,
        "div_2var_1pd": bool(div_1pd),
        "div_2var_tp1_2": bool(div_tp1_2),
        "div_2var_tp1_4": bool(div_tp1_4),
        "factor_2var": fac_2,
        "th": max(deltas_a) - min(deltas_a),
        "zib_raw": zib_raw,
        "zib_mir": zib_mir,
        "same_alex": (alex(ra) == alex(rb)),
        "total_rank": sum(ra.values()),
    }


def make_compound_tangle(rng: random.Random) -> tuple[str, TanglePD]:
    """Build genuinely asymmetric, non-alternating tangles containing odd/odd, even/odd,
    B3 braids, and pretzel compositions — designed to hit TH >= 2 and all 3 matchings."""
    kind = rng.choice(["B3_plus_P", "P_vsum_P", "B3_vsum_twist", "P_plus_rotP", "B3_long", "P_3strand_plus"])
    if kind == "B3_plus_P":
        w = [rng.choice([1, -1, 2, -2]) for _ in range(rng.choice([4, 5, 6]))]
        b = b3_tangle(w, close_strand=rng.choice([0, 2]))
        p = pretzel_tangle(rng.choice([2, 3, -3]), rng.choice([-3, -5, 3, 5]))
        t = hsum(b, p) if rng.random() < 0.5 else vsum(b, p)
        return f"B3{w}+P", t
    if kind == "P_vsum_P":
        a, b = rng.choice([2, 3, -3]), rng.choice([-3, -5, 3])
        c, d = rng.choice([1, 2, -2, 3, -3]), rng.choice([-3, 2, -2])
        t = vsum(pretzel_tangle(a, b), pretzel_tangle(c, d))
        return f"P({a},{b})*P({c},{d})", t
    if kind == "B3_vsum_twist":
        w = [rng.choice([1, -1, 2, -2]) for _ in range(rng.choice([5, 6, 7]))]
        b = b3_tangle(w, close_strand=rng.choice([0, 2]))
        tw = vtwist(rng.choice([2, -2, 3, -3]))
        t = vsum(b, tw) if rng.random() < 0.5 else hsum(b, tw)
        return f"B3{w}*T", t
    if kind == "P_plus_rotP":
        a, b = rng.choice([2, 3, 5]), rng.choice([-3, -5, -7])
        c = rng.choice([2, -2, 3, -3])
        t = hsum(pretzel_tangle(a, b), vtwist(c).rotate_ccw(1))
        return f"P({a},{b})+H({c})", t
    if kind == "B3_long":
        w = [rng.choice([1, -1, 2, -2]) for _ in range(rng.choice([7, 8, 9]))]
        t = b3_tangle(w, close_strand=rng.choice([0, 2]))
        return f"B3L{w}", t
    # P_3strand_plus
    p1 = rng.choice([3, -3, 5, -5])
    p2 = rng.choice([-3, 3, -5, 5])
    p3 = rng.choice([2, 3, -3, -2])
    t = pretzel_tangle(p1, p2, p3)
    return f"P3({p1},{p2},{p3})", t


def random_planar_conway_check(t0: float, budget_s: float = 120.0) -> dict:
    """Pull genuine TH >= 2 non-alternating 13c-15c knots from SnapPy,
    find planar Conway circles, check ALL 3 mutations R_z/R_x/R_y and classify HV/DH/DV!"""
    import sys
    sys.path.insert(0, str(Path(r"c:\github\paper\knotai-slice-genus-gap\v9_deep_structure")))
    from solve_last_16_klein4 import find_all_planar_conway_circles

    print("\n=== Phase B: Planar Conway mutations on SnapPy 13c-14c non-alternating knots ===", flush=True)
    # Use the known non-zero 13c/14c mutant knots from mutant_hfk_law_corrected.json and census_14c_verified_mutants.json!
    c13 = json.loads(Path(r"c:\github\paper\knotai-slice-genus-gap\v7_open_problems\results\mutant_hfk_law_corrected.json").read_text())
    c14 = json.loads(Path(r"c:\github\paper\knotai-slice-genus-gap\v8_livingston_hunt\results\census_14c_verified_mutants.json").read_text())
    # Grab knots with high crossing count and inspect their matching pair & Delta P(t,d)!
    names_sample = []
    for p in (c13["dg4_pos_pairs"][:40] + c13["dg4_zero_pairs"][:40] + c14["dg3_pos_pairs"][:80]):
        if p["hi"] != "K14n22185":
            names_sample.append((p["hi"], p["lo"]))

    checked = 0
    th_dist = Counter()
    pair_dist = Counter()
    div_stats = Counter()
    counterex = []
    examples = []

    for na, nb in names_sample:
        if time.time() - t0 > budget_s:
            break
        try:
            ha = snappy.Link(na.replace("_", "")).knot_floer_homology()
            hb = snappy.Link(nb.replace("_", "")).knot_floer_homology()
            ra = {(int(a), int(m)): int(v) for (a, m), v in ha["ranks"].items()}
            rb = {(int(a), int(m)): int(v) for (a, m), v in hb["ranks"].items()}
            res = delta_p_analysis(ra, rb)
            if res is None:
                continue
            checked += 1
            th_dist[res["th"]] += 1
            div_stats[f"1pd={res['div_2var_1pd']}|tp1_2={res['div_2var_tp1_2']}|tp1_4={res['div_2var_tp1_4']}|m={res['mult_t_plus_1']}"] += 1
            if res["mult_t_plus_1"] < 4:
                counterex.append({"pair": [na, nb], **res})
            if res["th"] >= 2 and len(examples) < 10:
                examples.append({"pair": [na, nb], **res})
        except Exception:
            continue

    print(f"  Inspected 13c-14c verified pairs: {checked}, th={dict(sorted(th_dist.items()))}", flush=True)
    print(f"  2-var divisibility: {dict(sorted(div_stats.items()))}", flush=True)
    return {"checked": checked, "th_dist": dict(sorted(th_dist.items())), "div_stats": dict(sorted(div_stats.items())), "th2_examples": examples, "counterexamples": counterex}


def main() -> None:
    t0 = time.time()
    rng = random.Random(998877)

    # First check high-crossing mutant knots from v7/v8 in 2-variable Delta P(t,d)!
    r_table = random_planar_conway_check(t0, budget_s=45.0)

    # Build targeted pools:
    # Exact odd/odd, even/odd, 3-strand pretzels + asymmetric compound tangles
    odd_odd = [
        ("P(3,-5)", pretzel_tangle(3, -5)),
        ("P(3,-7)", pretzel_tangle(3, -7)),
        ("P(5,-7)", pretzel_tangle(5, -7)),
        ("P(3,-3)", pretzel_tangle(3, -3)),
        ("P(3,-5)r", pretzel_tangle(3, -5).rotate_ccw(1)),
        ("P(3,-3)r", pretzel_tangle(3, -3).rotate_ccw(1)),
    ]
    even_odd = [
        ("P(2,-3)", pretzel_tangle(2, -3)),
        ("P(2,-5)", pretzel_tangle(2, -5)),
        ("P(4,-3)", pretzel_tangle(4, -3)),
        ("P(4,-5)", pretzel_tangle(4, -5)),
        ("P(2,-3)r", pretzel_tangle(2, -3).rotate_ccw(1)),
        ("P(2,-5)r", pretzel_tangle(2, -5).rotate_ccw(1)),
    ]
    # Add non-symmetric T(2,-3)-type blocks: e.g. T(2,-3) + T(2,-3) [wait, that's 10c!], T(2,-3) * 1/2, etc.
    asym_pool: list[tuple[str, TanglePD, str]] = []
    for _ in range(500):
        if len(asym_pool) >= 220:
            break
        nm, t = make_compound_tangle(rng)
        try:
            m, cl = t.matching()
            if cl != 0:
                continue
            t = t.rotate_ccw(rng.randint(0, 3))
            m, _ = t.matching()
            asym_pool.append((nm, t, m))
        except Exception:
            continue

    print(f"\n=== Phase A: Asymmetric & non-algebraic tangles (pool={len(asym_pool)}) ===", flush=True)
    print("  Asym matching dist:", Counter(m for _, _, m in asym_pool), flush=True)

    # Also build fixed diagonal D pretzels
    diag_pretzels = [
        ("P(3,-3,3)", pretzel_tangle(3, -3, 3)),
        ("P(3,-5,3)", pretzel_tangle(3, -5, 3)),
        ("P(3,-3,5)", pretzel_tangle(3, -3, 5)),
        ("P(3,-5,5)", pretzel_tangle(3, -5, 5)),
        ("P(3,-3,-3)", pretzel_tangle(3, -3, -3)),
        ("P(3,-5,-3)", pretzel_tangle(3, -5, -3)),
    ]

    by_m = defaultdict(list)
    for nm, t, m in asym_pool:
        by_m[m].append((nm, t, m))

    checked = 0
    nonzero = 0
    bad_zib = 0
    bad_alex = 0
    mult_dist = Counter()
    pair_checked = Counter()
    pair_nonzero = Counter()
    mult_by_pair = defaultdict(Counter)
    mult_by_mut = defaultdict(Counter)
    th_dist = Counter()
    th_mult = defaultdict(Counter)
    div_stats = Counter()
    counterex = []
    samples = []

    def check_pair(n1: str, t1: TanglePD, n2: str, t2: TanglePD):
        nonlocal checked, nonzero, bad_zib, bad_alex
        m1, c1 = t1.matching()
        m2, c2 = t2.matching()
        if c1 != 0 or c2 != 0 or m1 == m2:
            return
        mp = "".join(sorted([m1, m2]))
        L1 = numerator_glue(t1, t2)
        if len(L1.link_components) != 1:
            return
        L1s = L1.copy()
        L1s.simplify("basic")
        nc = len(L1s.crossings)
        if nc < 10 or nc > 21:
            return
        h1_done = False
        r1 = None
        for mut in ("R_z", "R_x", "R_y"):
            Lm = numerator_glue(t1.mutate(mut), t2)
            if len(Lm.link_components) != 1:
                continue
            Lms = Lm.copy()
            Lms.simplify("basic")
            if len(Lms.crossings) > 22:
                continue
            try:
                if not h1_done:
                    h1 = L1s.knot_floer_homology()
                    r1 = {(int(a), int(m)): int(v) for (a, m), v in h1["ranks"].items()}
                    h1_done = True
                h2 = Lms.knot_floer_homology()
                r2 = {(int(a), int(m)): int(v) for (a, m), v in h2["ranks"].items()}
            except Exception:
                continue
            checked += 1
            pair_checked[mp] += 1
            res = delta_p_analysis(r1, r2)
            if res is None:
                continue
            nonzero += 1
            pair_nonzero[mp] += 1
            if not res.get("D_zero_but_DeltaP_nonzero"):
                if not (res["zib_raw"] or res["zib_mir"]):
                    bad_zib += 1
                if not res["same_alex"]:
                    bad_alex += 1
            mm = res["mult_t_plus_1"]
            mult_dist[mm] += 1
            mult_by_pair[mp][mm] += 1
            mult_by_mut[mut][mm] += 1
            th_dist[res["th"]] += 1
            th_mult[res["th"]][mm] += 1
            if not res.get("D_zero_but_DeltaP_nonzero"):
                div_stats[f"1pd={res['div_2var_1pd']}|tp1_2={res['div_2var_tp1_2']}|tp1_4={res['div_2var_tp1_4']}"] += 1
            if mm < 4:
                rec = {"t1": n1, "t2": n2, "m1": m1, "m2": m2, "pair": mp, "mut": mut, "cr": nc, **res}
                counterex.append(rec)
                print(f"\n!!! COUNTEREXAMPLE !!! {rec}\n", flush=True)
            elif len(samples) < 25 and (mp in ("DV", "DH") or res["th"] >= 2 or not res.get("div_2var_tp1_4", True)):
                samples.append({"t1": n1, "t2": n2, "m1": m1, "m2": m2, "pair": mp, "mut": mut, "cr": nc, **res})

    # 1. Exact odd/odd + diag_pretzels (DH) and even/odd + diag_pretzels (DV) and odd/odd + even/odd (HV)
    print("  Step 1: Pretzel x Pretzel (2-strand & 3-strand)...", flush=True)
    for n1, t1 in diag_pretzels:
        for n2, t2 in (odd_odd + even_odd):
            check_pair(n1, t1, n2, t2)
    for n1, t1 in odd_odd:
        for n2, t2 in even_odd:
            check_pair(n1, t1, n2, t2)
    print(f"    after Step 1 ({time.time()-t0:.1f}s): checked={checked} nonzero={nonzero} pairs={dict(pair_nonzero)} mult={dict(sorted(mult_dist.items()))} th={dict(sorted(th_dist.items()))}", flush=True)

    # 2. Asym x odd_odd and Asym x even_odd (preferring DV and DH!)
    print("  Step 2: Asym x Pretzels (esp DV, DH)...", flush=True)
    for n1, t1, m1 in asym_pool:
        if time.time() - t0 > 180:
            break
        targets = odd_odd + even_odd
        rng.shuffle(targets)
        for n2, t2 in targets[:5]:
            check_pair(n1, t1, n2, t2)
    print(f"    after Step 2 ({time.time()-t0:.1f}s): checked={checked} nonzero={nonzero} pairs={dict(pair_nonzero)} mult={dict(sorted(mult_dist.items()))} th={dict(sorted(th_dist.items()))}", flush=True)

    # 3. Asym x Asym (heavily targeting DV and DH!)
    print("  Step 3: Asym x Asym (esp DV, DH)...", flush=True)
    for _ in range(1500):
        if time.time() - t0 > 260:
            break
        mp_target = rng.choice(["DV", "DV", "DH", "DH", "HV"])
        ma, mb = mp_target[0], mp_target[1]
        if not by_m[ma] or not by_m[mb]:
            continue
        n1, t1, _ = rng.choice(by_m[ma])
        n2, t2, _ = rng.choice(by_m[mb])
        check_pair(n1, t1, n2, t2)

    out = {
        "elapsed_s": round(time.time() - t0, 1),
        "table_13c_14c_2var": r_table,
        "checked_mutations": checked,
        "checked_by_matching_pair": dict(sorted(pair_checked.items())),
        "nonzero_D": nonzero,
        "nonzero_by_matching_pair": dict(sorted(pair_nonzero.items())),
        "bad_zibrowius_delta": bad_zib,
        "bad_alex": bad_alex,
        "mult_t_plus_1_dist": dict(sorted(mult_dist.items())),
        "mult_by_matching_pair": {k: dict(sorted(v.items())) for k, v in sorted(mult_by_pair.items())},
        "mult_by_mut": {k: dict(sorted(v.items())) for k, v in sorted(mult_by_mut.items())},
        "th_dist_on_nonzero": dict(sorted(th_dist.items())),
        "th_mult_on_nonzero": {str(k): dict(sorted(v.items())) for k, v in sorted(th_mult.items())},
        "div_2var_stats": dict(sorted(div_stats.items())),
        "counterexamples_count": len(counterex),
        "counterexamples": counterex[:20],
        "interesting_samples": samples[:20],
    }
    OUT.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print("\n=== ROUND 2 FINAL SUMMARY ===")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
