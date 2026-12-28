"""Test Conway mutations across ALL four non-algebraic tangles from Zibrowius's
kht++ ThinLinksAndConwaySpheres suite:
  - T_CKMC       (36 crossings)
  - T_16n197566  (12 crossings)
  - T_a          (11 crossings)
  - T_b          (18 crossings)

Tests:
  1. Non-algebraic x Non-algebraic pairs (e.g. T_a | T_b, T_a | T_16n197566, etc.)
  2. Each tangle paired with diverse pretzel / Montesinos / B3 / B4 tangles
Checks isometry distinction, Zibrowius delta-invariance, mult(t+1) (total and
per delta-slice), and fixed sign of Q(t) = D(t) / ((t-1)^2 (t+1)^4).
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
    vtwist,
)
from test_t_ckmc import T_CKMC_RAW, div_once, mult_at, parse_kht_morse, poly_vec

ZIB_TANGLES = {
    "T_16n197566": ("r2.x1.x1.r3.y2.y2.x1.y0.y0.u1.x1.r2.y1.y3.y1.y3.u4.u0", 2),
    "T_a": ("r1.l3.y0.y2.y0.y2.y2.u1.l3.y2.x4.y2.x4.x4.u3.x1.u2", 2),
    "T_b": ("l1.r3.y2.x0.y2.y1.y1.y1.y2.y2.x0.u1.l2.x1.y3.y3.y2.y2.y2.x1.y3.y3.u4.u2", 2),
    "T_CKMC": (T_CKMC_RAW, 1),
}


def parse_auto(word: str, n_top_hint: int) -> TanglePD:
    for nt in (n_top_hint, 2, 1, 3):
        try:
            t = parse_kht_morse(word, n_top=nt)
            return t
        except AssertionError:
            continue
    raise ValueError(f"Could not parse kht++ word: {word}")


def rand_word(rng, lo, hi, gens):
    while True:
        w = [rng.choice(gens) for _ in range(rng.randint(lo, hi))]
        if all(w[i] != -w[i + 1] for i in range(len(w) - 1)):
            return w


def rand_partner(rng):
    tw = lambda: rng.choice([-5, -4, -3, -2, 2, 3, 4, 5])
    k = rng.randrange(4)
    if k == 0:
        a, b = tw(), tw()
        return f"pretz({a},{b})", pretzel_tangle(a, b)
    elif k == 1:
        a, b, c = tw(), tw(), tw()
        return f"pretz3({a},{b},{c})", pretzel_tangle(a, b, c)
    elif k == 2:
        w = rand_word(rng, 4, 6, [1, -1, 2, -2])
        cs = rng.choice([0, 2])
        return f"B3({w},c={cs})", b3_tangle(w, close_strand=cs)
    else:
        w = rand_word(rng, 4, 6, [1, -1, 2, -2, 3, -3])
        caps = [(0, 1), (1, 2), (2, 3)]
        ct, cb = rng.choice(caps), rng.choice(caps)
        return f"B4({w},{ct},{cb})", b4_capped_tangle(w, cap_top=ct, cap_bot=cb)


def eval_pair(label, t1, t2, kind, max_c=38):
    try:
        A = numerator_glue(t1, t2)
        B = numerator_glue(t1.mutate(kind), t2)
    except ValueError:
        return {"status": "bad_pd"}
    if len(A.link_components) != 1 or len(B.link_components) != 1:
        return {"status": "link"}
    A.backtrack(25)
    B.backtrack(25)
    A.simplify("global")
    B.simplify("global")
    if len(A.crossings) > max_c or len(B.crossings) > max_c:
        return {"status": "skipped_large", "c": [len(A.crossings), len(B.crossings)]}
    try:
        same = A.exterior().is_isometric_to(B.exterior())
        if same:
            return {"status": "pair_same"}
    except Exception:
        pass
    try:
        a, _ = P.hfk_laurent(A)
        b, _ = P.hfk_laurent(B)
    except Exception as e:
        return {"status": "hfk_err_" + type(e).__name__}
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
        return {"status": "distinct_D_eq_0"}
    dv = poly_vec(tot)
    delta_bad = sum(1 for v in dl.values() if v != 0)
    km1 = mult_at(dv, -1)
    q, q_fixed = None, None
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
    return {
        "status": "HIT",
        "label": label,
        "kind": kind,
        "simp_c": [len(A.crossings), len(B.crossings)],
        "delta_bad": delta_bad,
        "mult_t_plus_1": km1,
        "Q_fixed": q_fixed,
        "Q": q,
        "slice_mults": slice_mults,
        "all_slices_fixed": slice_fixed,
    }


def main():
    t0 = time.time()
    parsed = {}
    for name, (word, nt) in ZIB_TANGLES.items():
        try:
            t = parse_auto(word, nt)
            parsed[name] = t
            print(f"[PARSED] {name}: {len(t.pd)} crossings, matching={t.matching()}")
        except Exception as e:
            print(f"[PARSE FAIL] {name}: {e}")

    stats = collections.Counter()
    hits = []

    # 1. Pair all Zibrowius tangles against each other (with optional 1 twist to change matching/avoid links)
    znames = sorted(parsed.keys())
    print("\n=== Phase 1: Zibrowius x Zibrowius ===")
    for i, n1 in enumerate(znames):
        for n2 in znames[i:]:
            for tw in (0, 1, -1):
                t2 = parsed[n2] if tw == 0 else hsum(parsed[n2], vtwist(tw))
                tag = f"{n1} | {n2}" + (f"+v({tw})" if tw else "")
                for kind in ("R_x", "R_y", "R_z"):
                    r = eval_pair(tag, parsed[n1], t2, kind, max_c=38)
                    stats[r["status"]] += 1
                    if r["status"] == "HIT":
                        hits.append(r)
                        print(f"[HIT] {tag} ({kind}) c={r['simp_c']} mult={r['mult_t_plus_1']} "
                              f"delta_bad={r['delta_bad']} Q_fixed={r['Q_fixed']} slices={r['slice_mults']} Q={r['Q']}", flush=True)

    # 2. Each small Zibrowius tangle (T_16n197566, T_a, T_b) paired with random partners
    rng = random.Random(20261229)
    print("\n=== Phase 2: T_16n197566, T_a, T_b x random partners ===")
    for n1 in ("T_16n197566", "T_a", "T_b"):
        if n1 not in parsed:
            continue
        t1 = parsed[n1]
        for _ in range(35):
            if time.time() - t0 > 180:
                break
            pname, t2 = rand_partner(rng)
            for kind in ("R_x", "R_y", "R_z"):
                r = eval_pair(f"{n1} | {pname}", t1, t2, kind, max_c=32)
                stats[r["status"]] += 1
                if r["status"] == "HIT":
                    hits.append(r)
                    print(f"[HIT] {n1} | {pname} ({kind}) c={r['simp_c']} mult={r['mult_t_plus_1']} "
                          f"delta_bad={r['delta_bad']} Q_fixed={r['Q_fixed']} slices={r['slice_mults']} Q={r['Q']}", flush=True)

    out = {
        "elapsed_s": round(time.time() - t0, 1),
        "parsed": {k: {"crossings": len(v.pd), "matching": list(v.matching())} for k, v in parsed.items()},
        "stats": dict(stats),
        "hits": hits,
    }
    out_path = os.path.join(HERE, "zibrowius_suite_results.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\nDone in {out['elapsed_s']}s. stats={dict(stats)}, hits={len(hits)}")
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
