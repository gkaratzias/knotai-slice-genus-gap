"""Targeted mutation sweep along Zibrowius's non-algebraic tangle T_CKMC
paired with diverse algebraic, pretzel, Montesinos, B3, and B4 tangles.

Checks:
  - Isometry distinction (ensures we aren't only testing trivial self-mutations)
  - Zibrowius delta-invariance (0 violations)
  - Exact (t+1)-multiplicity of D(t) and each individual delta-slice D_d(t)
  - Fixed-sign property of Q(t) = D(t) / ((t-1)^2 (t+1)^4)
"""
from __future__ import annotations

import collections
import json
import os
import random
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
LEMMA_D = os.path.normpath(os.path.join(HERE, "..", "lemma_d_hunt"))
sys.path.insert(0, LEMMA_D)
sys.dont_write_bytecode = True

import test_possibility_b as P
from hunt_lemma_d import (
    TanglePD,
    b3_tangle,
    b4_capped_tangle,
    hsum,
    numerator_glue,
    pretzel_tangle,
    vsum,
    vtwist,
)
from test_t_ckmc import T_CKMC_RAW, div_once, mult_at, parse_kht_morse, poly_vec


def rand_word(rng, lo, hi, gens):
    while True:
        w = [rng.choice(gens) for _ in range(rng.randint(lo, hi))]
        if all(w[i] != -w[i + 1] for i in range(len(w) - 1)):
            return w


def rand_partner(rng):
    tw = lambda: rng.choice([-5, -4, -3, -2, 2, 3, 4, 5])
    k = rng.randrange(5)
    if k == 0:
        a, b = tw(), tw()
        return f"pretz({a},{b})", pretzel_tangle(a, b)
    elif k == 1:
        a, b, c = tw(), tw(), tw()
        return f"pretz3({a},{b},{c})", pretzel_tangle(a, b, c)
    elif k == 2:
        a, b, c = tw(), tw(), tw()
        return f"mont({a},{b},{c})", hsum(pretzel_tangle(a, b), vtwist(c))
    elif k == 3:
        w = rand_word(rng, 4, 7, [1, -1, 2, -2])
        cs = rng.choice([0, 2])
        return f"B3({w},c={cs})", b3_tangle(w, close_strand=cs)
    else:
        w = rand_word(rng, 4, 7, [1, -1, 2, -2, 3, -3])
        caps = [(0, 1), (1, 2), (2, 3)]
        ct, cb = rng.choice(caps), rng.choice(caps)
        return f"B4({w},{ct},{cb})", b4_capped_tangle(w, cap_top=ct, cap_bot=cb)


def main():
    t0 = time.time()
    t_ckmc = parse_kht_morse(T_CKMC_RAW, n_top=1)
    rng = random.Random(20261228)
    stats = collections.Counter()
    hits = []
    # Also include 4 fixed classic non-trivial partners first
    fixed = [
        ("pretz(3,-3)", pretzel_tangle(3, -3)),
        ("pretz(3,-5)", pretzel_tangle(3, -5)),
        ("pretz(3,3,-2)", pretzel_tangle(3, 3, -2)),
        ("pretz(3,-3,2)", pretzel_tangle(3, -3, 2)),
        ("pretz(-3,3,-5)", pretzel_tangle(-3, 3, -5)),
        ("pretz(2,-3,5)", pretzel_tangle(2, -3, 5)),
    ]
    queue = list(fixed)
    while len(queue) < 40:
        queue.append(rand_partner(rng))

    # For T_CKMC (matching V), partner with matching H or D (or V) — test all 1-component knots
    for pname, pt in queue:
        try:
            m2, cl = pt.matching()
        except Exception:
            continue
        if cl:
            continue
        # Time budget: stop after 150s cleanly so we always save partial results
        if time.time() - t0 > 150:
            break
        for kind in ("R_x", "R_y", "R_z"):
            if time.time() - t0 > 150:
                break
            try:
                A = numerator_glue(t_ckmc, pt)
                B = numerator_glue(t_ckmc.mutate(kind), pt)
            except ValueError:
                stats["bad_pd"] += 1
                continue
            if len(A.link_components) != 1 or len(B.link_components) != 1:
                stats["link"] += 1
                continue
            A.backtrack(30)
            B.backtrack(30)
            A.simplify("global")
            B.simplify("global")
            if len(A.crossings) > 46 or len(B.crossings) > 46:
                stats["skipped_large"] += 1
                continue
            # Check non-isometric on sample (or every knot when fast)
            try:
                ea, eb = A.exterior(), B.exterior()
                same = ea.is_isometric_to(eb)
                stats["pair_same" if same else "pair_distinct"] += 1
                if same:
                    continue
            except Exception:
                stats["pair_undecided"] += 1
            try:
                a, _ = P.hfk_laurent(A)
                b, _ = P.hfk_laurent(B)
            except Exception as e:
                stats["hfk_err_" + type(e).__name__] += 1
                continue
            per = collections.defaultdict(collections.Counter)
            tot = collections.Counter()
            dl = collections.Counter()
            for k in set(a) | set(b):
                v = a.get(k, 0) - b.get(k, 0)
                if v:
                    per[k[1]][k[0]] += v
                    tot[k[0]] += v
                    dl[k[1]] += v
            if not tot and not any(dl.values()):
                stats["distinct_D_eq_0"] += 1
                continue
            dv = poly_vec(tot)
            delta_bad = sum(1 for v in dl.values() if v != 0)
            km1 = mult_at(dv, -1)
            q = None
            q_fixed = None
            if km1 >= 4 and mult_at(dv, 1) >= 2:
                q = list(dv)
                for _ in range(4):
                    q = div_once(q, -1)
                for _ in range(2):
                    q = div_once(q, 1)
                if q[0] < 0:
                    q = [-x for x in q]
                q_fixed = all(x >= 0 for x in q)
            slice_mults = {}
            slice_fixed = True
            for d, cnt in sorted(per.items()):
                cv = poly_vec(cnt)
                if not cv:
                    continue
                sm = mult_at(cv, -1)
                slice_mults[str(d)] = sm
                if sm >= 4 and mult_at(cv, 1) >= 2:
                    qs = list(cv)
                    for _ in range(4):
                        qs = div_once(qs, -1)
                    for _ in range(2):
                        qs = div_once(qs, 1)
                    if qs[0] < 0:
                        qs = [-x for x in qs]
                    if not all(x >= 0 for x in qs):
                        slice_fixed = False
            rec = {
                "partner": pname,
                "partner_matching": m2,
                "kind": kind,
                "simp_c": [len(A.crossings), len(B.crossings)],
                "delta_bad": delta_bad,
                "mult_t_plus_1": km1,
                "Q_fixed": q_fixed,
                "Q": q,
                "slice_mults": slice_mults,
                "all_slices_fixed": slice_fixed,
            }
            hits.append(rec)
            stats[f"HIT_mult_{km1}"] += 1
            print(
                f"[HIT] {pname} ({m2},{kind}) c={rec['simp_c']} delta_bad={delta_bad} "
                f"mult={km1} Q_fixed={q_fixed} slices={slice_mults} Q={q}",
                flush=True,
            )

    out = {
        "elapsed_s": round(time.time() - t0, 1),
        "stats": dict(stats),
        "hits": hits,
    }
    out_path = os.path.join(HERE, "t_ckmc_sweep_results.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\nDone in {out['elapsed_s']}s. stats={dict(stats)}, hits={len(hits)}")
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
