"""FALSIFICATION TEST for the empirical conjecture:
    For any 4-strand Conway mutation with D(t) = Delta HFK(A) != 0,
        (t + 1)^4 | D(t) in Z[t].

By symmetry t <-> t^-1, this is equivalent to:
    (1) sum_A (-1)^A D_A == 0          (gives (t+1)^2 | D(t))
    (2) sum_A (-1)^A * A^2 * D_A == 0  (together with (1), gives (t+1)^4 | D(t))

We try as hard as possible to BREAK this on:
  - Test A: ALL <=13c same-vol, same-alex, same-HFK-rank pairs with dg3 == 0
  - Test B: Random 4-strand Conway tangle mutations on 16-22 crossing knots
            (gluing two random 2-strand tangles, checking D(t) != 0).
"""
from __future__ import annotations

import json
import random
import re
from collections import Counter, defaultdict
from pathlib import Path

import snappy
import sympy as sp
from database_knotinfo import link_list

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "v9_deep_structure" / "results" / "falsify_t_plus_1_pow4_step1.json"


def check_d_poly(ra: dict, rb: dict) -> dict | None:
    as_ = sorted({k[0] for k in ra} | {k[0] for k in rb})
    diffs = {}
    for a in as_:
        dv = sum(v for (x, _), v in ra.items() if x == a) - sum(v for (x, _), v in rb.items() if x == a)
        if dv != 0:
            diffs[a] = dv
    if not diffs:
        return None
    s0 = sum((1 if a % 2 == 0 else -1) * dv for a, dv in diffs.items())
    s2 = sum((1 if a % 2 == 0 else -1) * (a * a) * dv for a, dv in diffs.items())
    s4 = sum((1 if a % 2 == 0 else -1) * (a ** 4) * dv for a, dv in diffs.items())
    min_a, max_a = min(diffs), max(diffs)
    full_vec = [diffs.get(a, 0) for a in range(min_a, max_a + 1)]

    t = sp.Symbol("t")
    poly = sp.Poly(sum(dv * t ** (a - min_a) for a, dv in diffs.items()), t, domain="ZZ")

    def mult(factor):
        k = 0
        q = sp.Poly(factor, t, domain="ZZ")
        cur = poly
        while True:
            quo, rem = sp.div(cur, q, domain="ZZ")
            if rem.is_zero:
                k += 1
                cur = quo
            else:
                return k

    m_minus1 = mult(t - 1)
    m_plus1 = mult(t + 1)
    return {
        "range": [min_a, max_a],
        "vec": full_vec,
        "sum_alt": s0,
        "sum_alt_A2": s2,
        "sum_alt_A4": s4,
        "mult_t_minus_1": m_minus1,
        "mult_t_plus_1": m_plus1,
        "div_t_plus_1_pow4": (m_plus1 >= 4),
    }


def test_a_13c_dg3_zero() -> dict:
    print("=== TEST A: ALL <=13c pairs with dg3 == 0 (same vol, det, alex, total_rank) ===")
    ks = [r for r in link_list() if r.get("name") not in (None, "", "Name", "name", "0_1")]
    groups: dict[int, list[dict]] = defaultdict(list)
    for r in ks:
        try:
            v = float(r["volume"])
            g3 = int(r["three_genus"])
            det = int(r["determinant"])
        except Exception:
            continue
        groups[round(v * 1e5)].append({
            "name": r["name"], "vol": v, "g3": g3, "det": det,
            "alex": str(r.get("alexander_polynomial", "")),
        })

    hfk_cache: dict[str, tuple[int, dict]] = {}
    checked = 0
    nonzero = 0
    passed = 0
    failed = []
    mult_dist = Counter()

    for g in groups.values():
        if len(g) < 2:
            continue
        for i in range(len(g)):
            for j in range(i + 1, len(g)):
                a, b = g[i], g[j]
                if a["g3"] != b["g3"] or a["det"] != b["det"] or a["alex"] != b["alex"]:
                    continue
                if abs(a["vol"] - b["vol"]) > 1e-5:
                    continue
                for nm in (a["name"], b["name"]):
                    if nm not in hfk_cache:
                        try:
                            h = snappy.Link(nm.replace("_", "")).knot_floer_homology()
                            rk = {(int(x), int(m)): int(v) for (x, m), v in h["ranks"].items()}
                            hfk_cache[nm] = (int(h["total_rank"]), rk)
                        except Exception:
                            hfk_cache[nm] = (-1, {})
                rka, ra = hfk_cache[a["name"]]
                rkb, rb = hfk_cache[b["name"]]
                if rka < 0 or rka != rkb:
                    continue
                checked += 1
                res = check_d_poly(ra, rb)
                if res is None:
                    continue
                nonzero += 1
                mult_dist[res["mult_t_plus_1"]] += 1
                if res["div_t_plus_1_pow4"]:
                    passed += 1
                else:
                    failed.append({"pair": [a["name"], b["name"]], "g3": a["g3"], **res})

    print(f"  Checked dg3 == 0 pairs:   {checked}")
    print(f"  Nonzero D(t) != 0 pairs:  {nonzero}")
    print(f"  mult(t+1) distribution:   {dict(sorted(mult_dist.items()))}")
    print(f"  (t+1)^4 | D(t):           {passed} / {nonzero}")
    print(f"  COUNTEREXAMPLES FOUND:    {len(failed)}")
    for f in failed[:10]:
        print("   !!! COUNTEREXAMPLE:", f)
    return {
        "checked_dg3_zero": checked,
        "nonzero_D": nonzero,
        "mult_t_plus_1_dist": dict(sorted(mult_dist.items())),
        "passed_pow4": passed,
        "counterexamples": failed,
    }


def random_rational_sum_tangle(rng: random.Random, k_terms: int = 3):
    from spherogram.links.tangles import RationalTangle
    t = RationalTangle(rng.choice([-3, -2, 2, 3, 4]), rng.choice([1, 2, 3]))
    for _ in range(k_terms - 1):
        op = rng.choice(["add", "mul"])
        r = RationalTangle(rng.choice([-3, -2, 2, 3, 4]), rng.choice([1, 2, 3]))
        t = (t + r) if op == "add" else (t * r)
    return t


def test_b_random_large_mutations(n_trials: int = 120, seed: int = 42) -> dict:
    print(f"\n=== TEST B: Random 2-tangle Conway mutations (16-24 crossings, {n_trials} trials) ===")
    rng = random.Random(seed)
    checked = 0
    nonzero = 0
    passed = 0
    failed = []
    mult_dist = Counter()
    cross_counts = []

    for i in range(n_trials):
        try:
            t1 = random_rational_sum_tangle(rng, rng.choice([2, 3]))
            t2 = random_rational_sum_tangle(rng, rng.choice([2, 3]))
            L1 = (t1 + t2).numerator_closure()
            L2 = (t1.rotate(2) + t2).numerator_closure()  # 180° in-plane Conway mutation
            if len(L1.link_components) != 1 or len(L2.link_components) != 1:
                continue
            L1.simplify("global")
            L2.simplify("global")
            nc = len(L1.crossings)
            if nc < 10 or nc > 24:
                continue
            h1 = L1.knot_floer_homology()
            h2 = L2.knot_floer_homology()
            if h1["total_rank"] != h2["total_rank"]:
                continue
            ra = {(int(x), int(m)): int(v) for (x, m), v in h1["ranks"].items()}
            rb = {(int(x), int(m)): int(v) for (x, m), v in h2["ranks"].items()}
            checked += 1
            cross_counts.append(nc)
            res = check_d_poly(ra, rb)
            if res is None:
                continue
            nonzero += 1
            mult_dist[res["mult_t_plus_1"]] += 1
            if res["div_t_plus_1_pow4"]:
                passed += 1
            else:
                failed.append({"trial": i, "crossings": nc, "dg3": int(h1["seifert_genus"]) - int(h2["seifert_genus"]), **res})
        except Exception:
            continue

    print(f"  Valid mutated knot pairs: {checked} (crossings range: {min(cross_counts) if cross_counts else 0}-{max(cross_counts) if cross_counts else 0})")
    print(f"  Nonzero D(t) != 0 pairs:  {nonzero}")
    print(f"  mult(t+1) distribution:   {dict(sorted(mult_dist.items()))}")
    print(f"  (t+1)^4 | D(t):           {passed} / {nonzero}")
    print(f"  COUNTEREXAMPLES FOUND:    {len(failed)}")
    for f in failed[:10]:
        print("   !!! COUNTEREXAMPLE:", f)
    return {
        "checked_random": checked,
        "crossings_range": [min(cross_counts), max(cross_counts)] if cross_counts else [],
        "nonzero_D": nonzero,
        "mult_t_plus_1_dist": dict(sorted(mult_dist.items())),
        "passed_pow4": passed,
        "counterexamples": failed,
    }


def main() -> None:
    res_a = test_a_13c_dg3_zero()
    res_b = test_b_random_large_mutations(n_trials=200, seed=42)
    OUT.write_text(json.dumps({"test_a_13c_dg3_zero": res_a, "test_b_random_large": res_b}, indent=2), encoding="utf-8")
    print(f"\nSaved: {OUT}")


if __name__ == "__main__":
    main()
