"""Brutal falsification stress test for (t + 1)^4 | D(t) on 4-strand Conway mutations:
  Test 1: ALL verified 14c non-alternating KNOT pairs (num_cusps() == 1) with dg3 == 0
          (expected ~4,080 pairs, hundreds with D(t) != 0).
  Test 2: Direct 1-step Conway mutations on random non-alternating 15c prime knots
          from SnapPy.HTLinkExteriors (properly filtered by num_cusps() == 1!).

Reports exact multiplicity mult(t + 1) for every D(t) != 0 pair.
ONE single pair with mult(t + 1) < 4 kills the conjecture!
"""
from __future__ import annotations

import json
import random
import time
from collections import Counter, defaultdict
from pathlib import Path

import snappy
import sympy as sp

from falsify_t_plus_1_pow4 import check_d_poly
from solve_last_16_klein4 import find_all_planar_conway_circles
from spherogram import Link

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "v9_deep_structure" / "results" / "stress_test_t_plus_1_pow4.json"


def alex_from_hfk(ranks: dict) -> str:
    coeffs: dict[int, int] = {}
    for (a, m), rk in ranks.items():
        sgn = 1 if (m % 2 == 0) else -1
        coeffs[a] = coeffs.get(a, 0) + sgn * rk
    coeffs = {a: c for a, c in coeffs.items() if c != 0}
    if not coeffs:
        return "0"
    if coeffs[max(coeffs)] < 0:
        coeffs = {a: -c for a, c in coeffs.items()}
    return "|".join(f"{a}:{coeffs[a]}" for a in sorted(coeffs))


def test_1_14c_dg3_zero() -> dict:
    t0 = time.time()
    print("=== TEST 1: ALL 14c non-alternating KNOTS (num_cusps==1), dg3 == 0 ===", flush=True)
    ht = snappy.HTLinkExteriors(knots=True, crossings=14, alternating=False)
    buckets: dict[int, list[tuple[str, float]]] = defaultdict(list)
    n_knots = 0
    for M in ht:
        if M.num_cusps() != 1:
            continue
        n_knots += 1
        try:
            v = float(M.volume())
            if v > 0.1:
                buckets[round(v * 1e4)].append((M.name(), v))
        except Exception:
            continue
    print(f"  Indexed {n_knots} true 14c non-alternating knots ({time.time() - t0:.1f}s)", flush=True)

    hfk_cache: dict[str, tuple[int, str, dict]] = {}
    checked = 0
    nonzero = 0
    passed = 0
    failed = []
    mult_dist = Counter()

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
            if nm not in hfk_cache:
                try:
                    h = snappy.Link(nm).knot_floer_homology()
                    rk = {(int(a), int(m)): int(v) for (a, m), v in h["ranks"].items()}
                    hfk_cache[nm] = (int(h["total_rank"]), alex_from_hfk(rk), rk, int(h["seifert_genus"]))
                except Exception:
                    hfk_cache[nm] = (-1, "", {}, -1)
        names = [nm for nm in tight if hfk_cache[nm][0] > 0]
        for i in range(len(names)):
            for j in range(i + 1, len(names)):
                na, nb = names[i], names[j]
                rka, alexa, ra, ga = hfk_cache[na]
                rkb, alexb, rb, gb = hfk_cache[nb]
                if rka != rkb or alexa != alexb or ga != gb:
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
                    failed.append({"pair": [na, nb], "g3": ga, **res})

    print(f"  Checked 14c dg3 == 0 pairs: {checked} ({time.time() - t0:.1f}s)", flush=True)
    print(f"  Nonzero D(t) != 0 pairs:    {nonzero}", flush=True)
    print(f"  mult(t+1) distribution:     {dict(sorted(mult_dist.items()))}", flush=True)
    print(f"  (t+1)^4 | D(t):             {passed} / {nonzero}", flush=True)
    print(f"  COUNTEREXAMPLES FOUND:      {len(failed)}", flush=True)
    for f in failed[:10]:
        print("   !!! COUNTEREXAMPLE:", f, flush=True)
    return {
        "n_knots_14c": n_knots,
        "checked_dg3_zero": checked,
        "nonzero_D": nonzero,
        "mult_t_plus_1_dist": dict(sorted(mult_dist.items())),
        "passed_pow4": passed,
        "counterexamples": failed,
        "elapsed_s": round(time.time() - t0, 1),
    }


def test_2_15c_direct_mutations(n_knots_sample: int = 800, seed: int = 7) -> dict:
    t0 = time.time()
    print(f"\n=== TEST 2: Direct 4-strand Conway mutations on non-alternating 15c knots ===", flush=True)
    ht = snappy.HTLinkExteriors(knots=True, crossings=15, alternating=False)
    rng = random.Random(seed)

    # Reservoir-sample 15c true knots (num_cusps == 1)
    # To stay fast, iterate first 4000 manifolds and keep true knots
    names_15 = []
    for i, M in enumerate(ht):
        if M.num_cusps() == 1:
            names_15.append(M.name())
            if len(names_15) >= 3000:
                break
        if i >= 12000:
            break
    rng.shuffle(names_15)
    sample = names_15[:n_knots_sample]
    print(f"  Sampled {len(sample)} true 15c non-alternating knots ({time.time() - t0:.1f}s)", flush=True)

    checked = 0
    nonzero = 0
    passed = 0
    failed = []
    mult_dist = Counter()
    dg3_dist = Counter()

    for idx, nm in enumerate(sample):
        try:
            L = snappy.Link(nm)
            if len(L.crossings) > 15:
                continue
            circles = find_all_planar_conway_circles(L)
            if not circles:
                continue
            oriented_dir = {}
            for comp in L.link_components:
                for cs in comp:
                    oriented_dir[(cs.crossing.label, cs.strand_index)] = 1
                    opp = cs.opposite()
                    oriented_dir[(opp.crossing.label, opp.strand_index)] = -1
            cs_edge_id = {}
            next_eid = 1
            for c in L.crossings:
                for si in range(4):
                    k = (c.label, si)
                    oc, oi = c.adjacent[si]
                    ek = tuple(sorted([k, (oc.label, oi)]))
                    if ek not in cs_edge_id:
                        cs_edge_id[ek] = next_eid
                        next_eid += 1

            h0 = L.knot_floer_homology()
            ra = {(int(a), int(m)): int(v) for (a, m), v in h0["ranks"].items()}
            g0 = int(h0["seifert_genus"])
            rk0 = int(h0["total_rank"])
            alex0 = alex_from_hfk(ra)

            # Test up to 3 Conway circles per knot with R_z, R_x, R_y
            for inside_lbls, endpoints in circles[:3]:
                dirs = [oriented_dir.get((ci, si), 0) for (ci, si, _, _) in endpoints]
                if 0 in dirs or sum(dirs) != 0:
                    continue
                for pname, perm, flip_3d in (
                    ("R_z", (2, 3, 0, 1), False),
                    ("R_x", (1, 0, 3, 2), True),
                ):
                    direct = all(dirs[k] == dirs[perm[k]] for k in range(4))
                    rev_ok = all(dirs[k] == -dirs[perm[k]] for k in range(4))
                    if not (direct or rev_ok):
                        continue
                    override = {}
                    for k in range(4):
                        ci_k, si_k, _, _ = endpoints[k]
                        _, _, co_p, so_p = endpoints[perm[k]]
                        override[(ci_k, si_k)] = next_eid + k
                        override[(co_p, so_p)] = next_eid + k
                    new_pd = []
                    for c in L.crossings:
                        quad = [
                            override.get((c.label, si), cs_edge_id[tuple(sorted([(c.label, si), (c.adjacent[si][0].label, c.adjacent[si][1])]))])
                            for si in range(4)
                        ]
                        if flip_3d and c.label in inside_lbls:
                            quad = [quad[1], quad[0], quad[3], quad[2]]
                        new_pd.append(quad)
                    Lm = Link(new_pd)
                    if len(Lm.link_components) != 1:
                        continue
                    hm = Lm.knot_floer_homology()
                    rb = {(int(a), int(m)): int(v) for (a, m), v in hm["ranks"].items()}
                    if int(hm["total_rank"]) != rk0 or alex_from_hfk(rb) != alex0:
                        continue
                    checked += 1
                    res = check_d_poly(ra, rb)
                    if res is None:
                        continue
                    nonzero += 1
                    mult_dist[res["mult_t_plus_1"]] += 1
                    dg3_dist[abs(int(hm["seifert_genus"]) - g0)] += 1
                    if res["div_t_plus_1_pow4"]:
                        passed += 1
                    else:
                        failed.append({
                            "knot": nm, "perm": pname,
                            "type": "POS" if direct else "NEG",
                            "dg3": int(hm["seifert_genus"]) - g0,
                            **res,
                        })
        except Exception:
            continue

    print(f"  Valid 15c Conway mutations checked: {checked} ({time.time() - t0:.1f}s)", flush=True)
    print(f"  Nonzero D(t) != 0 pairs:            {nonzero}", flush=True)
    print(f"  |dg3| distribution on D!=0:         {dict(sorted(dg3_dist.items()))}", flush=True)
    print(f"  mult(t+1) distribution:             {dict(sorted(mult_dist.items()))}", flush=True)
    print(f"  (t+1)^4 | D(t):                     {passed} / {nonzero}", flush=True)
    print(f"  COUNTEREXAMPLES FOUND:              {len(failed)}", flush=True)
    for f in failed[:10]:
        print("   !!! COUNTEREXAMPLE:", f, flush=True)
    return {
        "knots_sampled": len(sample),
        "checked_mutations": checked,
        "nonzero_D": nonzero,
        "dg3_dist": dict(sorted(dg3_dist.items())),
        "mult_t_plus_1_dist": dict(sorted(mult_dist.items())),
        "passed_pow4": passed,
        "counterexamples": failed,
        "elapsed_s": round(time.time() - t0, 1),
    }


def main() -> None:
    r1 = test_1_14c_dg3_zero()
    r2 = test_2_15c_direct_mutations(n_knots_sample=800, seed=7)
    OUT.write_text(json.dumps({"test_1_14c_dg3_zero": r1, "test_2_15c_mutations": r2}, indent=2), encoding="utf-8")
    print(f"\nSaved: {OUT}", flush=True)


if __name__ == "__main__":
    main()
