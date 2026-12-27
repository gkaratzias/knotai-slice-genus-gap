"""Pure Possibility B killer test!
T_1 = T(2, -3) [matching V = (1-2)(3-4)], whose ONLY irrational curves are
  i_1(0/1; 4,1) (+) i_1(0/1; 2,3)   [slope 0/1 = H (mod 2)!].
T_2 = ANY 4-ended tangle with matching D = (1-3)(2-4) [0 closed components].

Since T_1 has V = 1/0 (mod 2), T_2 has D = 1/1 (mod 2), and the ONLY shared
irrational curve has slope 0/1 = H (mod 2) not in {V, D}:
  EVERY single hit with Delta P(t, d) != 0 is a 100% pure Possibility B instance!

We divide Delta P(t, d) by (d+1)*(t+2+t^-1)*(t-t^-1) to read off T_2's exact
g_2(t, d) - g_2(t^-1, d) (or catch mult(t+1) == 2 immediately!).
"""
from __future__ import annotations

import json
import random
import time
from collections import Counter, defaultdict
from pathlib import Path

import sympy as sp

from hunt_lemma_d import TanglePD, b3_tangle, b4_capped_tangle, hsum, numerator_glue, pretzel_tangle, vsum, vtwist

OUT = Path(__file__).with_name("possibility_b_results.json")
t_sym, d_sym = sp.symbols("t d")


def hfk_laurent(L):
    h = L.knot_floer_homology()
    by_ad: dict[tuple[int, int], int] = defaultdict(int)
    for (a, m), v in h["ranks"].items():
        by_ad[(int(a), int(m) - int(a))] += int(v)
    return dict(by_ad), int(h["total_rank"])


def check_diff(d1: dict, d2: dict) -> dict | None:
    diff = {k: d1.get(k, 0) - d2.get(k, 0) for k in set(d1) | set(d2)}
    diff = {k: v for k, v in diff.items() if v != 0}
    if not diff:
        return None
    # Total D(t)
    by_a: dict[int, int] = defaultdict(int)
    for (a, dd), v in diff.items():
        by_a[a] += v
    by_a = {a: v for a, v in by_a.items() if v != 0}
    min_a = min(by_a)
    p1 = sp.Poly(sum(v * t_sym ** (a - min_a) for a, v in by_a.items()), t_sym, domain="ZZ")
    cur, q, k = p1, sp.Poly(t_sym + 1, t_sym, domain="ZZ"), 0
    while True:
        quo, rem = sp.div(cur, q, domain="ZZ")
        if rem.is_zero:
            k += 1
            cur = quo
        else:
            break
    expr_2 = sum(v * t_sym**a * d_sym**dd for (a, dd), v in diff.items())
    # Check exact division by (d+1)(t+2+t^-1)(t-t^-1)
    q_expr = sp.factor(sp.simplify(expr_2 / ((d_sym + 1) * (t_sym + 2 + 1 / t_sym) * (t_sym - 1 / t_sym))))
    q_half = sp.factor(sp.simplify(expr_2 / ((d_sym + 1) * (t_sym + 2 + 1 / t_sym) * (t_sym - 1 / t_sym) * (t_sym**sp.Rational(1,2) - t_sym**(-sp.Rational(1,2)))))) if k < 4 else None
    deltas1 = defaultdict(int)
    deltas2 = defaultdict(int)
    for (a, dd), v in d1.items(): deltas1[dd] += v
    for (a, dd), v in d2.items(): deltas2[dd] += v
    return {
        "mult_t_plus_1": k,
        "D_t_factor": str(sp.factor(p1.as_expr(), domain="ZZ")),
        "DeltaP_factor": str(sp.factor(expr_2, domain="ZZ")),
        "quot_over_1pd_Vt2_tm": str(q_expr),
        "quot_if_half_int": str(q_half) if q_half is not None else None,
        "th": max(deltas1) - min(deltas1),
        "zib_ok": (dict(deltas1) == dict(deltas2)),
    }


def make_d_pool(rng: random.Random) -> list[tuple[str, TanglePD]]:
    pool: list[tuple[str, TanglePD]] = []

    def try_add(nm: str, T: TanglePD):
        try:
            m, cl = T.matching()
            if cl == 0 and m == "D":
                pool.append((nm, T))
        except Exception:
            pass

    # 1. Explicit V_asym * v1 -> D (guaranteed slope 0/1 if V_asym has 0/1!)
    #    Use T(2,-3), T(2,-5), T(4,-3), T(4,-5) combined with other tangles, then * v1!
    for a1, b1 in [(2, -3), (2, -5), (4, -3), (3, -3), (3, -5)]:
        for a2, b2 in [(2, -3), (2, -5), (3, -3), (3, -5), (2, 1), (-2, 1), (1, 1), (-1, 1)]:
            P1 = pretzel_tangle(a1, b1)
            P2 = pretzel_tangle(a2, b2)
            for sgn in (1, -1):
                try_add(f"(P({a1},{b1})+P({a2},{b2}))*v{sgn}", vsum(hsum(P1, P2), vtwist(sgn)))
                try_add(f"(P({a1},{b1})*P({a2},{b2}))*v{sgn}", vsum(vsum(P1, P2), vtwist(sgn)))

    # 2. T(2,-3) + H(k) rotated? Wait: also V-tangles from (T(2n,-(2m+1)) + T(2a,-(2b+1))) * v1
    #    and T(p,q) + vtwist(k) * T(r,s)
    for a1, b1 in [(2, -3), (2, -5), (4, -3), (4, -5)]:
        for c in (2, -2, 3, -3):
            T_base = hsum(pretzel_tangle(a1, b1), vtwist(c))
            try_add(f"(P({a1},{b1})+T({c}))*v1", vsum(T_base, vtwist(1)))
            try_add(f"(P({a1},{b1})+T({c}))*v-1", vsum(T_base, vtwist(-1)))
            T_base2 = vsum(pretzel_tangle(a1, b1), vtwist(c))
            try_add(f"P({a1},{b1})*T({c})", T_base2)

    # 3. 3-strand braid tangles B3(w) with close_strand=0/2, with and without * v1
    for _ in range(450):
        k = rng.choice([4, 5, 6, 7, 8, 9])
        w = [rng.choice([1, -1, 2, -2]) for _ in range(k)]
        if any(w[i] == -w[i + 1] for i in range(k - 1)):
            continue
        if not (any(x > 0 for x in w) and any(x < 0 for x in w)):
            continue
        b = b3_tangle(w, close_strand=rng.choice([0, 2]))
        if b.matching() == ("D", 0):
            try_add(f"B3{w}", b)
        elif b.matching() == ("V", 0):
            try_add(f"B3{w}*v1", vsum(b, vtwist(1)))
            try_add(f"B3{w}*v-1", vsum(b, vtwist(-1)))

    # 4. 3-strand braid + P(2,-3) / P(3,-3) -> * v1 if V
    for _ in range(300):
        k = rng.choice([4, 5, 6])
        w = [rng.choice([1, -1, 2, -2]) for _ in range(k)]
        if any(w[i] == -w[i + 1] for i in range(k - 1)):
            continue
        b = b3_tangle(w, close_strand=rng.choice([0, 2]))
        p = pretzel_tangle(rng.choice([2, 3, -3]), rng.choice([-3, -5, 3]))
        c = hsum(b, p) if rng.random() < 0.5 else vsum(b, p)
        if c.matching() == ("D", 0):
            try_add(f"B3P{w}", c)
        elif c.matching() == ("V", 0):
            try_add(f"B3P{w}*v1", vsum(c, vtwist(1)))

    # 5. B4 capped tangles -> D
    for _ in range(150):
        k = rng.choice([5, 6, 7, 8])
        w = [rng.choice([1, -1, 2, -2, 3, -3]) for _ in range(k)]
        if any(w[i] == -w[i + 1] for i in range(k - 1)):
            continue
        b = b4_capped_tangle(w, cap_top=rng.choice([(1, 2), (2, 3), (0, 1)]), cap_bot=rng.choice([(1, 2), (2, 3), (0, 1)]))
        try:
            if b.matching() == ("D", 0):
                try_add(f"B4{w}", b)
            elif b.matching() == ("V", 0):
                try_add(f"B4{w}*v1", vsum(b, vtwist(1)))
        except Exception:
            pass

    return pool


def main() -> None:
    t0 = time.time()
    rng = random.Random(31415926)
    t1 = pretzel_tangle(2, -3)
    assert t1.matching() == ("V", 0)
    t1_rz = t1.mutate("R_z")

    pool = make_d_pool(rng)
    rng.shuffle(pool)
    print(f"Built {len(pool)} genuine D-matching tangles ({time.time()-t0:.1f}s)", flush=True)

    checked = 0
    hits = []
    counterex = []
    mult_dist = Counter()
    th_dist = Counter()
    bad_zib = 0

    for idx, (nm, t2) in enumerate(pool):
        if time.time() - t0 > 240:
            break
        L1 = numerator_glue(t1, t2)
        if len(L1.link_components) != 1:
            continue
        L1s = L1.copy()
        L1s.simplify("basic")
        if len(L1s.crossings) > 20 or len(L1s.crossings) < 9:
            continue
        L2 = numerator_glue(t1_rz, t2)
        L2s = L2.copy()
        L2s.simplify("basic")
        if len(L2s.crossings) > 21:
            continue
        try:
            d1, r1 = hfk_laurent(L1s)
            d2, r2 = hfk_laurent(L2s)
        except Exception:
            continue
        checked += 1
        res = check_diff(d1, d2)
        if res is None:
            continue
        if not res["zib_ok"]:
            bad_zib += 1
        mm = res["mult_t_plus_1"]
        mult_dist[mm] += 1
        th_dist[res["th"]] += 1
        rec = {"t2": nm, "cr": len(L1s.crossings), "rk": r1, **res}
        hits.append(rec)
        print(f"  HIT #{len(hits)}: {nm} cr={len(L1s.crossings)} rk={r1} th={res['th']} mult(t+1)={mm} q={res['quot_over_1pd_Vt2_tm']}", flush=True)
        if mm < 4:
            counterex.append(rec)
            print(f"\n!!! COUNTEREXAMPLE TO LEMMA D FOUND !!! {rec}\n", flush=True)

    # Also test T(2,-5)[V] and T(4,-3)[V] on the first 100 D-tangles!
    print("\n--- Bonus: T(2,-5)[V] + D-pool (first 120) ---", flush=True)
    t1b = pretzel_tangle(2, -5)
    t1b_rz = t1b.mutate("R_z")
    for nm, t2 in pool[:120]:
        if time.time() - t0 > 290:
            break
        L1 = numerator_glue(t1b, t2)
        if len(L1.link_components) != 1:
            continue
        L1s = L1.copy(); L1s.simplify("basic")
        if len(L1s.crossings) > 20:
            continue
        L2s = numerator_glue(t1b_rz, t2); L2s.simplify("basic")
        if len(L2s.crossings) > 21:
            continue
        try:
            d1, r1 = hfk_laurent(L1s)
            d2, r2 = hfk_laurent(L2s)
        except Exception:
            continue
        checked += 1
        res = check_diff(d1, d2)
        if res is None:
            continue
        if not res["zib_ok"]:
            bad_zib += 1
        mm = res["mult_t_plus_1"]
        mult_dist[mm] += 1
        th_dist[res["th"]] += 1
        rec = {"t1": "T(2,-5)", "t2": nm, "cr": len(L1s.crossings), "rk": r1, **res}
        hits.append(rec)
        print(f"  HIT(2,-5) #{len(hits)}: {nm} cr={len(L1s.crossings)} rk={r1} th={res['th']} mult(t+1)={mm} q={res['quot_over_1pd_Vt2_tm']}", flush=True)
        if mm < 4:
            counterex.append(rec)
            print(f"\n!!! COUNTEREXAMPLE TO LEMMA D FOUND !!! {rec}\n", flush=True)

    out = {
        "elapsed_s": round(time.time() - t0, 1),
        "pool_size": len(pool),
        "checked": checked,
        "hits_count": len(hits),
        "bad_zib": bad_zib,
        "mult_dist": dict(sorted(mult_dist.items())),
        "th_dist": dict(sorted(th_dist.items())),
        "counterexamples_count": len(counterex),
        "counterexamples": counterex,
        "hits": hits,
    }
    OUT.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print("\n=== POSSIBILITY B SUMMARY ===")
    print(json.dumps({k: v for k, v in out.items() if k != "hits"}, indent=2))


if __name__ == "__main__":
    main()
