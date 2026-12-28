"""Test whether f_{s,n} = f_{s,n}bar holds individually on real pure3b tangles!

Key mathematical idea:
- Rational closures Q(p/q) only constrain g_s(delta, u) = sum_n chi_n(u)(f_{s,n} - f_{s,n}bar) = 0.
- Non-rational H-matching tangles containing i_m(0/1) couple to i_n(0/1) in C(1) Case II
  with weight min(m, n), which weights i_1 and i_2 DIFFERENTLY from chi_n(u):
      for m = 1: min(1, 1) = 1, min(1, 2) = 1  vs  chi_1 = 1, chi_2 = u^2 + u^-2.
  So if a pure3b D- or V-tangle cancels i_2 against i_1 inside g_s = 0
  (i.e. f_{s,2} != f_{s,2}bar even though g_s = 0), gluing it with an asymmetric
  non-rational H-matching tangle containing i_m(0/1) WILL produce D != 0!

Step 1: Test our H-matching probes (from probes.json) against known asymmetric
        V-tangles P(2,-3), P(2,-5), P(4,-3) (which have i_1(0/1)) to confirm
        which H-probes are genuinely asymmetric (f^{(H)}_{0/1, n} != bar).
Step 2: Glue those H-probes against a diverse sample of pure3b D_H-tangles
        (from d_tangles_with_H_slope.json and vd_slopes.json) and V_H-tangles.
Step 3: Report exact counts, distinct non-isometric knot pairs, and full
        diagnostics (mult(t+1), per-slice mult, delta_bad, Q(t)) for every D != 0 hit.
"""
from __future__ import annotations

import collections
import json
import random
import sys
import time
from pathlib import Path

import sympy as sp

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
CASE3B = ROOT / "v9_deep_structure" / "case3b_round2"
sys.path.insert(0, str(ROOT / "v9_deep_structure" / "lemma_d_hunt"))
sys.path.insert(0, str(CASE3B))

from fix_slopes import cls, neg
from hunt_lemma_d import TanglePD, numerator_glue, pretzel_tangle
import test_possibility_b as P

t_sym = sp.Symbol("t")


def poly_mult_tp1(by_a: dict[int, int]) -> tuple[int, list[int], list[int]]:
    """Return (mult_{t+1}, Q_total_coeffs, D_coeffs) for Laurent poly sum_a c_a t^a."""
    nz = {a: v for a, v in by_a.items() if v != 0}
    if not nz:
        return 999, [], []
    min_a, max_a = min(nz), max(nz)
    d_coeffs = [nz.get(a, 0) for a in range(min_a, max_a + 1)]
    p = sp.Poly(sum(v * t_sym ** (a - min_a) for a, v in nz.items()), t_sym, domain="ZZ")
    q = sp.Poly(t_sym + 1, t_sym, domain="ZZ")
    mult = 0
    while True:
        quo, rem = sp.div(p, q, domain="ZZ")
        if rem.is_zero:
            mult += 1
            p = quo
        else:
            break
    q_coeffs = [int(c) for c in p.all_coeffs()]
    return mult, q_coeffs, d_coeffs


def analyze_diff(diff: dict[tuple[int, int], int]) -> dict:
    """Compute total mult(t+1), per-slice mult, delta_bad, and Q(t)."""
    by_a: dict[int, int] = collections.defaultdict(int)
    by_d: dict[int, dict[int, int]] = collections.defaultdict(lambda: collections.defaultdict(int))
    for (a, d), v in diff.items():
        if v != 0:
            by_a[a] += v
            by_d[d][a] += v
    tot_mult, tot_q, tot_d = poly_mult_tp1(by_a)
    slices = {}
    delta_bad = []
    for d in sorted(by_d):
        m, qc, dc = poly_mult_tp1(by_d[d])
        slices[str(d)] = {"mult": m, "Q": qc, "D": dc}
        if m < 4:
            delta_bad.append(d)
    return {
        "total_mult": tot_mult,
        "total_Q": tot_q,
        "total_D": tot_d,
        "per_slice": slices,
        "delta_bad": delta_bad,
        "n_terms": len(diff),
    }


def check_pair(T_probe: TanglePD, T_target: TanglePD, probe_name: str, target_name: str, target_slopes: dict, counts: collections.Counter, hits: list, iso_check_every: int = 1):
    """Glue T_probe + T_target and test all 3 mutations R_x, R_y, R_z."""
    A = numerator_glue(T_probe, T_target)
    if len(A.link_components) != 1:
        counts["link_skip"] += 1
        return
    A.simplify("global")
    if len(A.crossings) > 30:
        counts["large_skip"] += 1
        return
    h, _ = P.hfk_laurent(A)
    counts["tangle_pairs"] += 1
    for k in ("R_x", "R_y", "R_z"):
        B = numerator_glue(T_probe, T_target.mutate(k))
        if len(B.link_components) != 1:
            counts["mut_link_skip"] += 1
            continue
        B.simplify("global")
        g, _ = P.hfk_laurent(B)
        counts["mutant_pairs"] += 1
        diff = {q: h.get(q, 0) - g.get(q, 0) for q in set(h) | set(g) if h.get(q, 0) != g.get(q, 0)}
        if diff:
            info = analyze_diff(diff)
            counts[f"nonzero_mult_{info['total_mult']}"] += 1
            if info["delta_bad"]:
                counts["delta_bad_hits"] += 1
            try:
                is_same = A.exterior().is_isometric_to(B.exterior())
                iso_status = "same" if is_same else "distinct"
            except Exception:
                iso_status = "undecided"
            counts[f"hit_iso_{iso_status}"] += 1
            hits.append({
                "probe": probe_name,
                "target": target_name,
                "target_slopes": target_slopes,
                "mutation": k,
                "iso": iso_status,
                "crossings_A": len(A.crossings),
                "crossings_B": len(B.crossings),
                **info,
            })
            print(f"  *** HIT! {probe_name} x {target_name} ({k}) mult={info['total_mult']} delta_bad={info['delta_bad']} iso={iso_status} Q={info['total_Q']}")
        elif counts["mutant_pairs"] % iso_check_every == 0:
            try:
                counts["zero_iso_same" if A.exterior().is_isometric_to(B.exterior()) else "zero_iso_distinct"] += 1
            except Exception:
                counts["zero_iso_undecided"] += 1


def main():
    t0 = time.time()
    probes_data = json.load(open(HERE / "probes.json"))["h_probes"]
    # Deduplicate probes by PD+boundary
    h_probes = []
    seen_p = set()
    for p in probes_data:
        key = json.dumps(p["tangle"])
        if key not in seen_p:
            seen_p.add(key)
            h_probes.append(p)
    print(f"Loaded {len(h_probes)} distinct H-matching probes.")

    # Step 1: Test H-matching probes against P(2,-3), P(2,-5), P(4,-3) (known asymmetric V-tangles with i_1(0/1))
    print("\n=== STEP 1: Checking asymmetry of H-matching probes against P(2,-3), P(2,-5), P(4,-3) ===")
    v_asym_refs = [
        ("P(2,-3)", pretzel_tangle(2, -3), {"0/1": 2, "1/0": 2}),
        ("P(2,-5)", pretzel_tangle(2, -5), {"0/1": 2, "1/0": 2}),
        ("P(4,-3)", pretzel_tangle(4, -3), {"0/1": 2, "1/0": 2}),
    ]
    c_step1 = collections.Counter()
    hits_step1 = []
    asym_probes = []
    for p in h_probes:
        Tp = TanglePD(*p["tangle"])
        before = len(hits_step1)
        for vname, Tv, vsl in v_asym_refs:
            check_pair(Tp, Tv, p["name"], vname, vsl, c_step1, hits_step1, iso_check_every=3)
        if len(hits_step1) > before:
            asym_probes.append(p)
    print(f"Step 1 summary: {dict(c_step1)}")
    print(f"Asymmetric H-probes (D != 0 vs P(2,-3)/P(2,-5)/P(4,-3)): {len(asym_probes)}/{len(h_probes)}")
    for p in asym_probes:
        print(f"  ASYM: {p['name']} slopes={p['slopes']} cr={len(p['tangle'][0])}")

    # Load pure3b D_H and V_H pools
    H = json.load(open(CASE3B / "all_hits.json"))
    R = json.load(open(CASE3B / "vd_slopes.json"))["pairs"]
    V = {}
    D = {}
    for r in R:
        x = H[r["hit_index"]]
        V[json.dumps([x["t1"]["pd"], x["t1"]["boundary"]])] = (r["t1_slopes"], x["t1"]["name"])
        D[json.dumps([x["t2"]["pd"], x["t2"]["boundary"]])] = (r["t2_slopes"], x["t2"]["name"])
    for w in json.load(open(CASE3B / "d_tangles_with_H_slope.json")):
        D.setdefault(json.dumps(w["tangle"]), (w["slopes"], "pool"))

    D_H = [(k, sl, nm) for k, (sl, nm) in D.items() if any(cls(s) == "H" for s in sl)]
    V_H = [(k, sl, nm) for k, (sl, nm) in V.items() if any(cls(s) == "H" for s in sl)]
    # Sort by descending H-slope weight, then ascending crossing count, and pick a diverse sample
    def sort_key(item):
        k, sl, nm = item
        hw = sum(w for s, w in sl.items() if cls(s) == "H")
        return (-hw, len(json.loads(k)[0]))

    rng = random.Random(42)
    # Take top 15 by H-weight + 25 random from remainder (up to 40 D_H tangles)
    D_H.sort(key=sort_key)
    d_sample = D_H[:15] + rng.sample(D_H[15:], min(25, len(D_H) - 15))
    V_H.sort(key=sort_key)
    v_sample = V_H[:10] + rng.sample(V_H[10:], min(15, len(V_H) - 10))

    # Choose best H-probes for Step 2: prioritize asymmetric probes, else smallest cr with high 0/1 weight
    active_probes = asym_probes[:4] if asym_probes else sorted(h_probes, key=lambda p: (len(p["tangle"][0]), -p["slopes"].get("0/1", 0)))[:4]
    # Also include 1-2 pure-0/1 probes with high weight (e.g., B3P[1,-2,-2,-2] w=54, B3[1,2,-1,2,1,-2,1,-2] w=18)
    for p in h_probes:
        if p["slopes"] == {"0/1": 54} or p["slopes"] == {"0/1": 18}:
            if p not in active_probes:
                active_probes.append(p)
    print(f"\nUsing {len(active_probes)} H-probes in Step 2/3:")
    for p in active_probes:
        print(f"  {p['name']} slopes={p['slopes']} cr={len(p['tangle'][0])} asym={p in asym_probes}")

    # Step 2: H-probes x pure3b D_H sample
    print(f"\n=== STEP 2: Testing {len(active_probes)} H-probes x {len(d_sample)} pure3b D_H tangles ===")
    c_step2 = collections.Counter()
    hits_step2 = []
    for p in active_probes:
        Tp = TanglePD(*p["tangle"])
        for k, sl, nm in d_sample:
            if time.time() - t0 > 300:
                print("  [time budget reached in Step 2]")
                break
            Td = TanglePD(*json.loads(k))
            check_pair(Tp, Td, p["name"], f"D:{nm}(cr={len(Td.pd)})", sl, c_step2, hits_step2, iso_check_every=5)
    print(f"Step 2 summary: {dict(c_step2)}")

    # Step 3: H-probes x pure3b V_H sample
    print(f"\n=== STEP 3: Testing {len(active_probes)} H-probes x {len(v_sample)} pure3b V_H tangles ===")
    c_step3 = collections.Counter()
    hits_step3 = []
    for p in active_probes:
        Tp = TanglePD(*p["tangle"])
        for k, sl, nm in v_sample:
            if time.time() - t0 > 420:
                print("  [time budget reached in Step 3]")
                break
            Tv = TanglePD(*json.loads(k))
            check_pair(Tp, Tv, p["name"], f"V:{nm}(cr={len(Tv.pd)})", sl, c_step3, hits_step3, iso_check_every=5)
    print(f"Step 3 summary: {dict(c_step3)}")

    out = {
        "elapsed_s": round(time.time() - t0, 2),
        "asym_probes_found": [p["name"] for p in asym_probes],
        "active_probes": [{"name": p["name"], "slopes": p["slopes"], "asym_vs_P2m3": p in asym_probes} for p in active_probes],
        "step1": {"counts": dict(c_step1), "hits": hits_step1},
        "step2": {"counts": dict(c_step2), "hits": hits_step2},
        "step3": {"counts": dict(c_step3), "hits": hits_step3},
    }
    out_path = HERE / "results_H_probes.json"
    json.dump(out, open(out_path, "w"), indent=2)
    print(f"\nSaved {out_path} in {out['elapsed_s']}s")


if __name__ == "__main__":
    main()
