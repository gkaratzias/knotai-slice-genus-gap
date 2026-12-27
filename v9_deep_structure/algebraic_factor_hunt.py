"""Exact algebraic factorization of the 2-variable HFK difference polynomial

    Delta P(t, d) = sum_{A, delta} (rk HFK(K1, A, M) - rk HFK(K2, A, M)) * t^A * d^delta

with delta = M - A, across all 541 verified <=14c Conway mutant pairs (dg3 > 0
and <=13c dg4=0 pairs in mutant_hfk_law_corrected.json) plus the genus-2 mutant
pair K14n22185 / K14n22589.
"""
from __future__ import annotations

import json
from collections import Counter
from pathlib import Path

import snappy
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
C13 = ROOT / "v7_open_problems" / "results" / "mutant_hfk_law_corrected.json"
C14 = ROOT / "v8_livingston_hunt" / "results" / "census_14c_verified_mutants.json"
T14 = ROOT / "v9_deep_structure" / "results" / "hfk_templates_14c.json"
OUT = ROOT / "v9_deep_structure" / "results" / "algebraic_factor_hunt.json"

t, d = sp.symbols("t d")


def mult_of_factor_1var(poly: sp.Poly, fac_expr: sp.Expr) -> int:
    if poly.is_zero:
        return 999
    fac = sp.Poly(fac_expr, t, domain="ZZ")
    k = 0
    cur = poly
    while True:
        quo, rem = sp.div(cur, fac, domain="ZZ")
        if rem.is_zero:
            k += 1
            cur = quo
        else:
            return k


def analyze_1var_vector(vec: list[int], min_a: int | None = None) -> dict:
    """Factor a 1-variable coefficient list in Z[t] and check (t-1)^2 (t+1)^4."""
    poly = sp.Poly(sum(c * t**i for i, c in enumerate(vec)), t, domain="ZZ")
    m_minus = mult_of_factor_1var(poly, t - 1)
    m_plus = mult_of_factor_1var(poly, t + 1)
    base = sp.Poly((t - 1) ** 2 * (t + 1) ** 4, t, domain="ZZ")
    q_base, r_base = sp.div(poly, base, domain="ZZ")
    base_4 = sp.Poly((t - 1) ** 2 * (t + 1) ** 2, t, domain="ZZ")
    q_base4, r_base4 = sp.div(poly, base_4, domain="ZZ")
    return {
        "vec": vec,
        "min_a": min_a,
        "deg": poly.degree(),
        "mult_t_minus_1": m_minus,
        "mult_t_plus_1": m_plus,
        "factor_ZZ": str(sp.factor(poly.as_expr(), domain="ZZ")),
        "div_by_tm1_2_tp1_4": bool(r_base.is_zero),
        "quot_after_tm1_2_tp1_4": str(q_base.as_expr()) if r_base.is_zero else None,
        "quot_after_tm1_2_tp1_2": str(q_base4.as_expr()) if r_base4.is_zero else None,
        "quot_after_tm1_2_tp1_2_factor": (
            str(sp.factor(q_base4.as_expr(), domain="ZZ")) if r_base4.is_zero else None
        ),
    }


def delta_sum_dict(ra: dict[tuple[int, int], int], mirror: bool = False) -> dict[int, int]:
    out: dict[int, int] = {}
    for (a, m), v in ra.items():
        dd = (-m + a) if mirror else (m - a)
        out[dd] = out.get(dd, 0) + v
    return out


def mirror_ranks(ra: dict[tuple[int, int], int]) -> dict[tuple[int, int], int]:
    return {(-a, -m): v for (a, m), v in ra.items()}


def diff_terms(ra: dict[tuple[int, int], int], rb: dict[tuple[int, int], int]) -> dict[tuple[int, int], int]:
    """Return {(A, delta): diff} with only nonzero entries, delta = M - A."""
    da: dict[tuple[int, int], int] = {}
    db: dict[tuple[int, int], int] = {}
    for (a, m), v in ra.items():
        da[(a, m - a)] = da.get((a, m - a), 0) + v
    for (a, m), v in rb.items():
        db[(a, m - a)] = db.get((a, m - a), 0) + v
    out: dict[tuple[int, int], int] = {}
    for k in set(da) | set(db):
        val = da.get(k, 0) - db.get(k, 0)
        if val != 0:
            out[k] = val
    return out


def shifted_poly_2var(terms: dict[tuple[int, int], int]) -> tuple[sp.Poly, int, int]:
    """Shift Laurent polynomial Delta P(t, d) into Z[t, d] by t^(-min_A) d^(-min_d)."""
    if not terms:
        return sp.Poly(0, t, d, domain="ZZ"), 0, 0
    min_a = min(a for a, _ in terms)
    min_d = min(dd for _, dd in terms)
    expr = sum(v * t ** (a - min_a) * d ** (dd - min_d) for (a, dd), v in terms.items())
    return sp.Poly(expr, t, d, domain="ZZ"), min_a, min_d


def eval_d_1var(terms: dict[tuple[int, int], int], d_val: int) -> sp.Poly:
    """Evaluate Delta P(t, d_val) as a shifted polynomial in Z[t]."""
    by_a: dict[int, int] = {}
    for (a, dd), v in terms.items():
        by_a[a] = by_a.get(a, 0) + v * (d_val**dd)
    nz = {a: v for a, v in by_a.items() if v != 0}
    if not nz:
        return sp.Poly(0, t, domain="ZZ")
    min_a = min(nz)
    return sp.Poly(sum(v * t ** (a - min_a) for a, v in nz.items()), t, domain="ZZ")


def fmt_laurent(terms: dict[tuple[int, int], int]) -> str:
    if not terms:
        return "0"
    expr = sum(v * t**a * d**dd for (a, dd), v in sorted(terms.items()))
    return str(expr)


def vec_key_from_terms(terms: dict[tuple[int, int], int]) -> tuple[int, ...]:
    by_a: dict[int, int] = {}
    for (a, _), v in terms.items():
        by_a[a] = by_a.get(a, 0) + v
    nz = [a for a, v in by_a.items() if v != 0]
    if not nz:
        return ()
    return tuple(by_a.get(a, 0) for a in range(min(nz), max(nz) + 1))


def canonical_vec_key(vec: tuple[int, ...]) -> tuple[int, ...]:
    for x in vec:
        if x != 0:
            return vec if x > 0 else tuple(-c for c in vec)
    return vec


def check_candidate_factors(poly2: sp.Poly, candidates: list[sp.Expr]) -> dict[str, bool]:
    res: dict[str, bool] = {}
    for c_expr in candidates:
        q = sp.Poly(c_expr, t, d, domain="ZZ")
        _, rem = sp.div(poly2, q, domain="ZZ")
        res[str(c_expr)] = bool(rem.is_zero)
    return res


def analyze_pair(na: str, nb: str, hfk_cache: dict[str, dict], candidates: list[sp.Expr]) -> dict:
    terms = diff_terms(hfk_cache[na], hfk_cache[nb])
    p2, min_a, min_d = shifted_poly_2var(terms)
    p_d1 = eval_d_1var(terms, 1)
    p_dm1 = eval_d_1var(terms, -1)
    max_a = max((a for a, _ in terms), default=0)
    max_d = max((dd for _, dd in terms), default=0)
    # Check Delta P(t, d) divisibility by candidates
    cand_div = check_candidate_factors(p2, candidates)
    # Also compute exact factorization in Z[t, d]
    fac_2var = str(sp.factor(p2.as_expr(), domain="ZZ"))
    # Per-delta polynomials (shifted to Z[t])
    by_d: dict[int, dict[int, int]] = {}
    for (a, dd), v in terms.items():
        by_d.setdefault(dd, {})[a] = v
    per_delta = {}
    for dd in sorted(by_d):
        slice_d = by_d[dd]
        lo, hi = min(slice_d), max(slice_d)
        vec = [slice_d.get(a, 0) for a in range(lo, hi + 1)]
        p_s = sp.Poly(sum(c * t**i for i, c in enumerate(vec)), t, domain="ZZ")
        per_delta[str(dd)] = {
            "A_range": [lo, hi],
            "vec": vec,
            "mult_t_minus_1": mult_of_factor_1var(p_s, t - 1),
            "mult_t_plus_1": mult_of_factor_1var(p_s, t + 1),
            "factor_ZZ": str(sp.factor(p_s.as_expr(), domain="ZZ")),
        }
    return {
        "pair": [na, nb],
        "A_range": [min_a, max_a],
        "delta_range": [min_d, max_d],
        "n_terms": len(terms),
        "total_D_vec": list(vec_key_from_terms(terms)),
        "mult_tp1_at_d_plus1": mult_of_factor_1var(p_d1, t + 1),
        "mult_tm1_at_d_plus1": mult_of_factor_1var(p_d1, t - 1),
        "D_at_d_minus1_is_zero": bool(p_dm1.is_zero),
        "mult_tp1_at_d_minus1": mult_of_factor_1var(p_dm1, t + 1),
        "mult_tm1_at_d_minus1": mult_of_factor_1var(p_dm1, t - 1),
        "D_at_d_minus1_factor": "0" if p_dm1.is_zero else str(sp.factor(p_dm1.as_expr(), domain="ZZ")),
        "shifted_factor_2var": fac_2var,
        "laurent_expr": fmt_laurent(terms),
        "candidate_div": cand_div,
        "per_delta": per_delta,
    }


def main() -> None:
    t14 = json.loads(T14.read_text(encoding="utf-8"))
    c13 = json.loads(C13.read_text(encoding="utf-8"))
    c14 = json.loads(C14.read_text(encoding="utf-8"))

    print("=== 1. EXACT FACTORIZATION IN Z[t] OF THE 8 VECTORS IN hfk_templates_14c.json ===")
    eight_vec_results = []
    for item in t14["top_vectors"]:
        res = analyze_1var_vector(item["vec"], min_a=item["range"][0])
        res["count_14c"] = item["count"]
        eight_vec_results.append(res)
        print(
            f"  x{item['count']:3d}  range={str(item['range']):8s}  m(t-1)={res['mult_t_minus_1']}  "
            f"m(t+1)={res['mult_t_plus_1']}  div(tm1^2*tp1^4)={res['div_by_tm1_2_tp1_4']}"
        )
        print(f"        factor: {res['factor_ZZ']}")
        if res["div_by_tm1_2_tp1_4"]:
            print(f"        quot/(t-1)^2(t+1)^4 = {res['quot_after_tm1_2_tp1_4']}")
        else:
            print(f"        quot/(t-1)^2(t+1)^2 = {res['quot_after_tm1_2_tp1_2_factor']}")

    pairs_13 = [(p["hi"], p["lo"]) for p in c13["dg4_pos_pairs"] + c13["dg4_zero_pairs"]]
    pairs_14 = [
        (p["hi"], p["lo"])
        for p in c14["dg3_pos_pairs"]
        if (p["hi"], p["lo"]) != ("K14n22185", "K14n22589")
    ]
    all_conway = pairs_13 + pairs_14
    print(f"\nLoading HFK for {len(all_conway)} Conway mutant pairs + K14n22185/K14n22589...")

    hfk_cache: dict[str, dict[tuple[int, int], int]] = {}
    for na, nb in all_conway + [("K14n22185", "K14n22589")]:
        for nm in (na, nb):
            if nm not in hfk_cache:
                h = snappy.Link(nm.replace("_", "")).knot_floer_homology()
                hfk_cache[nm] = {(int(a), int(m)): int(v) for (a, m), v in h["ranks"].items()}

    candidates: list[sp.Expr] = [
        t + d,
        t * d + 1,
        1 + d,
        1 - d,
        t - d,
        t * d - 1,
        t**2 - 1,
        t**2 * d - 1,
        t**2 * d + 1,
        t**2 + d,
        t + 1,
        t - 1,
        (t + 1) ** 2,
        (t + 1) ** 3,
        (t + 1) ** 4,
        (t - 1) ** 2,
        (t**2 - 1) ** 2,
        (t - 1) ** 2 * (t + 1) ** 4,
    ]

    # Sweep all 541 Conway mutants
    cand_hits = Counter()
    mult_d1_tp1 = Counter()
    mult_dm1_tp1 = Counter()
    mult_d1_tm1 = Counter()
    mult_dm1_tm1 = Counter()
    d_dm1_zero = 0
    total_vec_counts = Counter()
    total_vec_rep: dict[tuple[int, ...], tuple[str, str]] = {}
    counterexamples: dict[str, list[list[str]]] = {str(c): [] for c in candidates}
    global_gcd: sp.Poly | None = None
    distinct_2var_shifted: Counter[str] = Counter()
    distinct_2var_rep: dict[str, tuple[str, str]] = {}

    for na, nb in all_conway:
        terms = diff_terms(hfk_cache[na], hfk_cache[nb])
        p2, _, _ = shifted_poly_2var(terms)
        p_d1 = eval_d_1var(terms, 1)
        p_dm1 = eval_d_1var(terms, -1)

        if global_gcd is None:
            global_gcd = p2
        else:
            global_gcd = sp.gcd(global_gcd, p2)

        m_d1_p = mult_of_factor_1var(p_d1, t + 1)
        m_d1_m = mult_of_factor_1var(p_d1, t - 1)
        m_dm1_p = mult_of_factor_1var(p_dm1, t + 1)
        m_dm1_m = mult_of_factor_1var(p_dm1, t - 1)
        mult_d1_tp1[m_d1_p] += 1
        mult_d1_tm1[m_d1_m] += 1
        mult_dm1_tp1[m_dm1_p] += 1
        mult_dm1_tm1[m_dm1_m] += 1
        if p_dm1.is_zero:
            d_dm1_zero += 1

        vk = canonical_vec_key(vec_key_from_terms(terms))
        total_vec_counts[vk] += 1
        if vk not in total_vec_rep:
            total_vec_rep[vk] = (na, nb)

        s2 = str(p2.as_expr())
        distinct_2var_shifted[s2] += 1
        if s2 not in distinct_2var_rep:
            distinct_2var_rep[s2] = (na, nb)

        for c_expr in candidates:
            cs = str(c_expr)
            q = sp.Poly(c_expr, t, d, domain="ZZ")
            _, rem = sp.div(p2, q, domain="ZZ")
            if rem.is_zero:
                cand_hits[cs] += 1
            elif len(counterexamples[cs]) < 5:
                counterexamples[cs].append([na, nb])

    # Check chirality-aligned (mirror K2 when raw delta differs & mirror matches)
    aligned_gcd: sp.Poly | None = None
    mirror_fixed = 0
    raw_mismatch = 0
    aligned_div_master = 0
    aligned_quot_counts: Counter[str] = Counter()
    aligned_fail: list[list[str]] = []
    for na, nb in all_conway:
        ra, rb = hfk_cache[na], hfk_cache[nb]
        if delta_sum_dict(ra) != delta_sum_dict(rb):
            raw_mismatch += 1
            if delta_sum_dict(ra) == delta_sum_dict(rb, mirror=True):
                rb = mirror_ranks(rb)
                mirror_fixed += 1
        terms = diff_terms(ra, rb)
        p2, _, _ = shifted_poly_2var(terms)
        aligned_gcd = p2 if aligned_gcd is None else sp.gcd(aligned_gcd, p2)
        master = sp.Poly((d + 1) * (t - 1) ** 2 * (t + 1) ** 4, t, d, domain="ZZ")
        quo, rem = sp.div(p2, master, domain="ZZ")
        if rem.is_zero:
            aligned_div_master += 1
            # Canonicalize sign of leading term
            q_expr = quo.as_expr()
            if quo.LC() < 0:
                q_expr = -q_expr
            aligned_quot_counts[str(sp.factor(q_expr, domain="ZZ"))] += 1
        elif len(aligned_fail) < 5:
            aligned_fail.append([na, nb])

    print(f"\n=== 2b. CHIRALITY-ALIGNED 2-VARIABLE CHECK (ALL {len(all_conway)} CONWAY MUTANTS) ===")
    print(f"  Raw delta-graded mismatches:   {raw_mismatch}/{len(all_conway)}")
    print(f"  Fixed by mirroring K2:         {mirror_fixed}/{raw_mismatch}")
    print(f"  Aligned Global GCD in Z[t, d]: {sp.factor(aligned_gcd.as_expr(), domain='ZZ') if aligned_gcd is not None else 'None'}")
    print(f"  Divisible by (d+1)(t-1)^2(t+1)^4: {aligned_div_master}/{len(all_conway)}")
    if aligned_fail:
        print(f"  Remaining failures:            {aligned_fail}")
    print(f"  Distinct canonical quotients Q(t, d): {len(aligned_quot_counts)}")
    for qs, cnt in aligned_quot_counts.most_common():
        print(f"    x{cnt:3d} : {qs}")

    print(f"\n=== 2. UNIVERSAL SWEEP OVER ALL {len(all_conway)} CONWAY MUTANTS (<=14c) ===")
    print(f"  Global GCD in Z[t, d] of shifted Delta P(t, d): {sp.factor(global_gcd.as_expr(), domain='ZZ') if global_gcd is not None else 'None'}")
    print(f"  Delta P(t, -1) == 0 count:           {d_dm1_zero}/{len(all_conway)}")
    print(f"  mult(t+1) in Delta P(t, +1) = D(t):  {dict(sorted(mult_d1_tp1.items()))}")
    print(f"  mult(t-1) in Delta P(t, +1) = D(t):  {dict(sorted(mult_d1_tm1.items()))}")
    print(f"  mult(t+1) in Delta P(t, -1):         {dict(sorted(mult_dm1_tp1.items()))}")
    print(f"  mult(t-1) in Delta P(t, -1):         {dict(sorted(mult_dm1_tm1.items()))}")
    print(f"  Distinct canonical total D(t) vecs:  {len(total_vec_counts)}")
    print(f"  Distinct shifted Delta P(t, d):      {len(distinct_2var_shifted)}")

    print("\n  Candidate 2-variable factor divisibility (exact in Z[t, d]):")
    for c_expr in candidates:
        cs = str(c_expr)
        hits = cand_hits[cs]
        ce = counterexamples[cs]
        ce_str = f"  ex fail: {ce[:3]}" if ce else ""
        print(f"    {cs:24s} : {hits:3d} / {len(all_conway)}{ce_str}")

    print("\n  All distinct canonical total D(t) vectors across 541 Conway mutants:")
    all_conway_1var = []
    for vk, cnt in total_vec_counts.most_common():
        r = analyze_1var_vector(list(vk))
        r["count_541"] = cnt
        r["rep_pair"] = list(total_vec_rep[vk])
        all_conway_1var.append(r)
        print(f"    x{cnt:3d} rep={total_vec_rep[vk]}  m(t-1)={r['mult_t_minus_1']} m(t+1)={r['mult_t_plus_1']}  factor={r['factor_ZZ']}")

    # Analyze requested named representatives + one rep from each total D(t) vector
    named_pairs = [
        ("11n_34", "11n_42"),
        ("11n_45", "11n_39"),
        ("K14n4056", "K14n4179"),
        ("K14n20507", "K14n20495"),
        ("K14n22185", "K14n22589"),
    ]
    seen_pairs = set()
    rep_list: list[tuple[str, str]] = []
    for p in named_pairs + [total_vec_rep[vk] for vk, _ in total_vec_counts.most_common()]:
        if p not in seen_pairs:
            seen_pairs.add(p)
            rep_list.append(p)

    # Ensure named pairs are in cache
    for na, nb in rep_list:
        for nm in (na, nb):
            if nm not in hfk_cache:
                h = snappy.Link(nm.replace("_", "")).knot_floer_homology()
                hfk_cache[nm] = {(int(a), int(m)): int(v) for (a, m), v in h["ranks"].items()}

    print("\n=== 3. DETAILED 2-VARIABLE ANALYSIS OF REPRESENTATIVE PAIRS ===")
    rep_results = []
    for na, nb in rep_list:
        r = analyze_pair(na, nb, hfk_cache, candidates)
        rep_results.append(r)
        print(f"\n  Pair: {na} vs {nb}")
        print(f"    A={r['A_range']}, delta={r['delta_range']}, n_terms={r['n_terms']}")
        print(f"    D(t) = P(t,1) vec: {r['total_D_vec']}  [m(t-1)={r['mult_tm1_at_d_plus1']}, m(t+1)={r['mult_tp1_at_d_plus1']}]")
        print(f"    P(t,-1): {'0' if r['D_at_d_minus1_is_zero'] else r['D_at_d_minus1_factor']}  [m(t-1)={r['mult_tm1_at_d_minus1']}, m(t+1)={r['mult_tp1_at_d_minus1']}]")
        print(f"    Shifted P(t,d) factor in Z[t,d]: {r['shifted_factor_2var']}")
        for dd, info in r["per_delta"].items():
            print(f"      delta={dd:>3s} A={info['A_range']} m(t-1)={info['mult_t_minus_1']} m(t+1)={info['mult_t_plus_1']}  {info['factor_ZZ']}")

    # Inspect the 14c vectors specifically for exact (t+d), (td+1), (1+d) check
    pair_14_by_vec: dict[tuple[int, ...], tuple[str, str]] = {}
    for p in c14["dg3_pos_pairs"]:
        na, nb = p["hi"], p["lo"]
        terms = diff_terms(hfk_cache[na], hfk_cache[nb])
        vk = canonical_vec_key(vec_key_from_terms(terms))
        if vk not in pair_14_by_vec:
            pair_14_by_vec[vk] = (na, nb)

    payload = {
        "eight_vectors_14c_json": eight_vec_results,
        "conway_541_sweep": {
            "count": len(all_conway),
            "global_gcd_2var_shifted": str(sp.factor(global_gcd.as_expr(), domain="ZZ")) if global_gcd is not None else None,
            "delta_P_at_d_minus1_zero_count": d_dm1_zero,
            "mult_tp1_at_d_plus1": {str(k): v for k, v in sorted(mult_d1_tp1.items())},
            "mult_tm1_at_d_plus1": {str(k): v for k, v in sorted(mult_d1_tm1.items())},
            "mult_tp1_at_d_minus1": {str(k): v for k, v in sorted(mult_dm1_tp1.items())},
            "mult_tm1_at_d_minus1": {str(k): v for k, v in sorted(mult_dm1_tm1.items())},
            "distinct_canonical_total_D_vecs": len(total_vec_counts),
            "distinct_shifted_2var_polys": len(distinct_2var_shifted),
            "candidate_factor_hits": dict(cand_hits),
            "candidate_counterexamples": counterexamples,
            "all_canonical_D_vectors": all_conway_1var,
            "chirality_aligned": {
                "raw_delta_mismatch_count": raw_mismatch,
                "fixed_by_mirroring_k2": mirror_fixed,
                "global_gcd_2var_shifted": str(sp.factor(aligned_gcd.as_expr(), domain="ZZ")) if aligned_gcd is not None else None,
                "div_by_master_count": aligned_div_master,
                "failures": aligned_fail,
                "distinct_quotients": dict(aligned_quot_counts.most_common()),
            },
        },
        "representatives": rep_results,
    }
    OUT.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"\nSaved: {OUT}")


if __name__ == "__main__":
    main()
