"""Ultra-targeted hunt for Possibility B ({V, D} with matching irrational slope p/q = 0/1 = H mod 2).
Also inspects the closure-rank signature of our known DV hits from Round 2:
  - P3(3,3,-3) [D]
  - B3[-1, 2, -1, -2, -2]*T [V]
  - B3[1, -2, 1, -2]+P [D]
  - B3[2, -1, -2, -1, 1, -2]+P [V]
And hunts 3000+ non-algebraic DV pairs (B3, B4, compound pretzels, V*v1, H+h1, etc.)
plus TH >= 2 DV pairs!
"""
from __future__ import annotations

import json
import random
import time
from collections import Counter, defaultdict
from pathlib import Path

import sympy as sp

from hunt_lemma_d import TanglePD, b3_tangle, b4_capped_tangle, hsum, numerator_glue, pretzel_tangle, vsum, vtwist

OUT = Path(__file__).with_name("hunt_pure_vd.json")
t_sym, d_sym = sp.symbols("t d")


def hfk_ad(L):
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
    by_a: dict[int, int] = defaultdict(int)
    for (a, dd), v in diff.items():
        by_a[a] += v
    by_a = {a: v for a, v in by_a.items() if v != 0}
    if not by_a:
        return {"mult_t_plus_1": 999, "D_zero": True}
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
    deltas1 = defaultdict(int)
    deltas2 = defaultdict(int)
    for (a, dd), v in d1.items():
        deltas1[dd] += v
    for (a, dd), v in d2.items():
        deltas2[dd] += v
    expr_2 = sum(v * t_sym**a * d_sym**dd for (a, dd), v in diff.items())
    min_d = min(dd for _, dd in diff)
    p2 = sp.Poly(sum(v * t_sym ** (a - min_a) * d_sym ** (dd - min_d) for (a, dd), v in diff.items()), t_sym, d_sym, domain="ZZ")
    div_1pd = sp.rem(p2, sp.Poly(d_sym + 1, t_sym, d_sym, domain="ZZ"), domain="ZZ").is_zero
    div_tp1_4 = sp.rem(p2, sp.Poly((t_sym + 1) ** 4, t_sym, d_sym, domain="ZZ"), domain="ZZ").is_zero
    return {
        "mult_t_plus_1": k,
        "th": max(deltas1) - min(deltas1),
        "zib_ok": (dict(deltas1) == dict(deltas2)),
        "div_2var_1pd": bool(div_1pd),
        "div_2var_tp1_4": bool(div_tp1_4),
        "factor_2var": str(sp.factor(expr_2, domain="ZZ")),
    }


def make_pool(rng: random.Random, want_m: str, target_n: int = 160) -> list[tuple[str, TanglePD]]:
    out: list[tuple[str, TanglePD]] = []
    seen = set()

    def try_add(nm: str, T: TanglePD):
        if nm in seen:
            return
        try:
            m, cl = T.matching()
            if cl == 0 and m == want_m:
                seen.add(nm)
                out.append((nm, T))
        except Exception:
            pass

    # Explicit rich families known to carry i_n(0/1) (or sheared curves)
    # 1. Twisted 2-strand pretzels (V for even/odd, H for odd/odd; *v1 -> D for V!)
    for a, b in [(2, -3), (2, -5), (4, -3), (4, -5), (3, -3), (3, -5), (3, -7), (5, -5)]:
        P = pretzel_tangle(a, b)
        try_add(f"P({a},{b})", P)
        try_add(f"P({a},{b})r", P.rotate_ccw(1))
        try_add(f"P({a},{b})*v1", vsum(P, vtwist(1)))
        try_add(f"P({a},{b})*v-1", vsum(P, vtwist(-1)))
        try_add(f"P({a},{b})+h1", hsum(P, vtwist(1).rotate_ccw(1)))
        try_add(f"P({a},{b})+h-1", hsum(P, vtwist(-1).rotate_ccw(1)))

    # 2. 3-strand pretzels (odd, odd, odd -> D!)
    for a in (3, -3, 5, -5):
        for b in (-3, 3, -5, 5):
            for c in (3, -3, 2, -2, 5):
                if abs(a) + abs(b) + abs(c) <= 13:
                    P3 = pretzel_tangle(a, b, c)
                    try_add(f"P3({a},{b},{c})", P3)
                    try_add(f"P3({a},{b},{c})r", P3.rotate_ccw(1))

    # 3. Mixed-sign 2-pretzel compositions (produces TH >= 2!)
    for _ in range(160):
        a, b = rng.choice([2, 3, -3, 4]), rng.choice([-3, -5, 3, 5])
        c, d = rng.choice([2, 3, -3, -2]), rng.choice([-3, 3, -5, 2, -2])
        P1, P2 = pretzel_tangle(a, b), pretzel_tangle(c, d)
        T = vsum(P1, P2) if rng.random() < 0.5 else hsum(P1, P2)
        if rng.random() < 0.4:
            T = vsum(T, vtwist(rng.choice([1, -1])))
        if rng.random() < 0.5:
            T = T.rotate_ccw(rng.randint(0, 3))
        try_add(f"PP({a},{b},{c},{d})", T)

    # 4. Mixed-sign B3 braids (with and without *v1 / *P / +twist)
    for _ in range(600):
        if len(out) >= target_n:
            break
        k = rng.choice([5, 6, 7, 8, 9])
        w = [rng.choice([1, -1, 2, -2]) for _ in range(k)]
        if any(w[i] == -w[i + 1] for i in range(k - 1)):
            continue
        if not (any(x > 0 for x in w) and any(x < 0 for x in w)):
            continue
        if not (any(abs(x) == 1 for x in w) and any(abs(x) == 2 for x in w)):
            continue
        b = b3_tangle(w, close_strand=rng.choice([0, 2]))
        mode = rng.choice(["raw", "v1", "h1", "rot", "p"])
        if mode == "v1":
            b = vsum(b, vtwist(rng.choice([1, -1])))
        elif mode == "h1":
            b = hsum(b, vtwist(rng.choice([1, -1])).rotate_ccw(1))
        elif mode == "rot":
            b = b.rotate_ccw(rng.choice([1, 2, 3]))
        elif mode == "p":
            p = pretzel_tangle(rng.choice([2, 3]), rng.choice([-3, -5]))
            b = vsum(b, p) if rng.random() < 0.5 else hsum(b, p)
        try_add(f"B3_{mode}_{w}", b)

    # 5. B4 capped tangles
    for _ in range(150):
        if len(out) >= target_n + 20:
            break
        k = rng.choice([5, 6, 7, 8])
        w = [rng.choice([1, -1, 2, -2, 3, -3]) for _ in range(k)]
        if any(w[i] == -w[i + 1] for i in range(k - 1)):
            continue
        if not (any(x > 0 for x in w) and any(x < 0 for x in w)):
            continue
        b = b4_capped_tangle(w, cap_top=rng.choice([(1, 2), (2, 3), (0, 1)]), cap_bot=rng.choice([(1, 2), (2, 3), (0, 1)]))
        try_add(f"B4_{w}", b)

    rng.shuffle(out)
    return out


def closure_sig(T: TanglePD) -> dict:
    """Compute rational-closure ranks for Q(0), Q(inf), Q(1), Q(-1), Q(2), Q(-2), Q(1/2), Q(-1/2)."""
    from spherogram import Link
    def close_pair(r1, r2):
        b = T.boundary
        rep = {b[r1[1]]: b[r1[0]], b[r2[1]]: b[r2[0]]}
        def sub(e):
            while e in rep: e = rep[e]
            return e
        pd = [[sub(x) for x in q] for q in T.pd]
        vals = sorted({x for q in pd for x in q})
        mp = {v: i + 1 for i, v in enumerate(vals)}
        return Link([[mp[x] for x in q] for q in pd])

    res = {}
    m = T.matching()[0]
    if m != "H":
        L = close_pair((0, 1), (2, 3))
        if len(L.link_components) == 1:
            res["0/1"] = L.knot_floer_homology()["total_rank"]
    if m != "V":
        L = close_pair((0, 2), (1, 3))
        if len(L.link_components) == 1:
            res["inf"] = L.knot_floer_homology()["total_rank"]
    for nm, Q in [("1", vtwist(1)), ("-1", vtwist(-1)), ("2", vtwist(2)), ("-2", vtwist(-2)), ("1/2", vtwist(2).rotate_ccw(1)), ("-1/2", vtwist(-2).rotate_ccw(1))]:
        if m == Q.matching()[0]:
            continue
        L = numerator_glue(T, Q)
        if len(L.link_components) == 1:
            res[nm] = L.knot_floer_homology()["total_rank"]
    return res


def main() -> None:
    t0 = time.time()
    rng = random.Random(20260405)

    print("=== Inspecting known DV hit tangles from Round 2 ===", flush=True)
    for nm, T in [
        ("P3(3,3,-3)[D]", pretzel_tangle(3, 3, -3)),
        ("P3(3,3,-3).rot[D]", pretzel_tangle(3, 3, -3).rotate_ccw(1)),
        ("P3(5,-3,3)[D]", pretzel_tangle(5, -3, 3)),
        ("P3(3,-3,3)[D]", pretzel_tangle(3, -3, 3)),
    ]:
        print(f"  {nm} m={T.matching()}: {closure_sig(T)}", flush=True)

    # Specifically check P3(3,3,-3) against B3_V (slope check!) and hunt HUGE DV pool
    v_pool = make_pool(rng, "V", 180)
    d_pool = make_pool(rng, "D", 180)
    print(f"\nPools built: V={len(v_pool)}, D={len(d_pool)} ({time.time()-t0:.1f}s)", flush=True)

    # Also construct explicit 2-arc DV pairs via (T_V, T_D) where BOTH have small crossing count (10..21)
    checked = 0
    hits = []
    counterex = []
    mult_dist = Counter()
    th_dist = Counter()
    bad_zib = 0
    bad_2var = 0
    mut_dist = Counter()

    # Step 1: P3(3,3,-3)[D] x v_pool (first 40)
    # Step 2: 2800 random (D, V) pairs from d_pool x v_pool (heavy B3/B4/PP non-algebraic!)
    pairs_to_test: list[tuple[str, TanglePD, str, TanglePD]] = []
    # Prioritize genuine non-algebraic B3/B4/PP first!
    for _ in range(2800):
        dnm, td = rng.choice(d_pool)
        vnm, tv = rng.choice(v_pool)
        pairs_to_test.append((dnm, td, vnm, tv))
    for dnm, td in [("P3(3,3,-3)", pretzel_tangle(3, 3, -3)), ("P3(3,-3,3)", pretzel_tangle(3, -3, 3))]:
        for vnm, tv in v_pool[:50]:
            pairs_to_test.append((dnm, td, vnm, tv))

    print(f"Testing {len(pairs_to_test)} candidate DV pairs (all 3 Klein-4 mutations)...", flush=True)
    for idx, (n1, t1, n2, t2) in enumerate(pairs_to_test):
        if time.time() - t0 > 240:
            break
        if len(t1.pd) + len(t2.pd) > 22:
            continue
        try:
            L1 = numerator_glue(t1, t2)
        except Exception:
            continue
        if len(L1.link_components) != 1:
            continue
        L1s = L1.copy()
        L1s.simplify("basic")
        nc = len(L1s.crossings)
        if nc < 10 or nc > 20:
            continue
        d1 = None
        for mut in ("R_z", "R_y", "R_x"):
            try:
                L2 = numerator_glue(t1.mutate(mut), t2)
            except Exception:
                continue
            L2s = L2.copy()
            L2s.simplify("basic")
            if len(L2s.crossings) > 21:
                continue
            try:
                if d1 is None:
                    d1, r1 = hfk_ad(L1s)
                d2, r2 = hfk_ad(L2s)
            except Exception:
                continue
            checked += 1
            res = check_diff(d1, d2)
            if res is None:
                continue
            if res.get("D_zero"):
                hits.append({"t1": n1, "t2": n2, "mut": mut, "cr": nc, **res})
                continue
            if not res["zib_ok"]:
                bad_zib += 1
            if not (res["div_2var_1pd"] and res["div_2var_tp1_4"]):
                bad_2var += 1
            mm = res["mult_t_plus_1"]
            mult_dist[mm] += 1
            th_dist[res["th"]] += 1
            mut_dist[mut] += 1
            rec = {"t1": n1, "t2": n2, "mut": mut, "cr": nc, "rk": r1, **res}
            hits.append(rec)
            if mm < 4:
                counterex.append(rec)
                print(f"\n!!! COUNTEREXAMPLE TO LEMMA D FOUND !!! {rec}\n", flush=True)
            elif len(hits) <= 20 or res["th"] >= 2:
                print(f"  DV HIT #{len(hits)}: {n1}[D] + {n2}[V] {mut} cr={nc} rk={r1} th={res['th']} m={mm} fac={res['factor_2var']}", flush=True)

    # Compute closure_sig for up to 5 distinct hit pairs (to check slope!)
    slope_checks = []
    seen_s = set()
    for h in hits[:10]:
        key = (h["t1"], h["t2"])
        if key in seen_s or h.get("D_zero"):
            continue
        seen_s.add(key)
        slope_checks.append(h)

    out = {
        "elapsed_s": round(time.time() - t0, 1),
        "checked_dv_mutations": checked,
        "hits_count": len(hits),
        "bad_zib": bad_zib,
        "bad_2var_tp1_4": bad_2var,
        "mult_dist": dict(sorted(mult_dist.items())),
        "th_dist": dict(sorted(th_dist.items())),
        "mut_dist": dict(sorted(mut_dist.items())),
        "counterexamples_count": len(counterex),
        "counterexamples": counterex[:20],
        "sample_hits": hits[:30],
    }
    OUT.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print("\n=== PURE DV SUMMARY ===")
    print(json.dumps({k: v for k, v in out.items() if k != "sample_hits"}, indent=2))


if __name__ == "__main__":
    main()
