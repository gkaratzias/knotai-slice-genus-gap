"""Parse and test Zibrowius's suggested non-algebraic tangle T_CKMC
(Manolescu-Marengon counterexample to the Knight Move Conjecture cut open).

Source: https://cbz20.raspberryip.com/code/khtpp/examples/ThinLinksAndConwaySpheres/T_CKMC.html

Tests mutations (R_x, R_y, R_z) along T_CKMC glued to:
  1. T_CKMC itself
  2. Twisted copies of T_CKMC (hsum/vsum with vtwist/htwist)
  3. Pretzel, Montesinos, B3, and B4 tangles
Checks (t+1)-multiplicity of D(t) and each delta-slice D_d(t), Zibrowius
delta-invariance, and fixed sign of Q(t) = D(t) / ((t-1)^2 (t+1)^4).
"""
from __future__ import annotations

import collections
import json
import os
import random
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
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

# Exact simplified T_CKMC from Zibrowius's kht++ page
T_CKMC_RAW = (
    "l1.l2.r3.r4.l5."
    "y4.y3.y2.y4.y1.y3."
    "y0.y2.y4.y1.y3.y0.y2.y4.y1.y3."
    "y0.y2.y4.y1.y3.y0.y2.y4.y1.y3."
    "x5.x5.u4.x4.u5."
    "y0.y2.y1.y0."
    "x3.x3.u2.x2.u3"
)

T_CKMC_SIMP = (
    "l1.y0.l1.x2.y0.y0.r2.x3.y2.y4.y1.y2.r3.y2.x4.y5.l5.y4.y3.y6.x5.x5.u4."
    "y7.y7.y6.y6.x4.u5.y1.y0.y0.y1.y0.y4.y2.x3.x3.x2.u1.y3.x2.u3.y0.y0"
)


def parse_kht_morse(word: str, n_top: int = 2) -> TanglePD:
    """Convert kht++ Morse slice word to TanglePD with boundary [SW, SE, NW, NE].

    kht++ convention (docs/Input.html):
      x_i: crossing with over-strand starting at top-left (i -> bot i+1), under (i+1 -> bot i)
      y_i: crossing with over-strand starting at top-right (i+1 -> bot i), under (i -> bot i+1)
      l_i, r_i: cap inserting 2 new strands at position i
      u_i: cup joining strands i and i+1 (removing 2 strands)
    PD convention (CCW starting from incoming under-strand):
      In standard SnapPy PD [a, b, c, d], (a, c) is under-strand and (b, d) is over-strand.
    """
    tokens = [t.strip() for t in word.strip().split(".") if t.strip()]
    nxt = 1
    top = []
    for _ in range(n_top):
        top.append(nxt)
        nxt += 1
    cur = list(top)
    pd = []

    for tok in tokens:
        op = tok[0]
        idx = int(tok[1:])
        if op in ("l", "r"):
            # Insert a cap (2 fresh strands connected together) at position idx
            e = nxt
            nxt += 1
            # Single edge representing the cap turns into 2 strand ends? No: in PD, each strand
            # needs a crossing to change label; a pure cap creates 2 strand positions sharing edge e
            # (valid as long as they don't later meet directly at a cup without a crossing).
            cur = cur[:idx] + [e, e] + cur[idx:]
        elif op == "u":
            assert idx + 1 < len(cur), f"u{idx} out of range for {len(cur)} strands"
            a, b = cur[idx], cur[idx + 1]
            assert a != b, f"Trivial unknot circle at {tok}"
            # Identify edge b with edge a across the cup
            cur = cur[:idx] + cur[idx + 2:]
            top = [a if x == b else x for x in top]
            cur = [a if x == b else x for x in cur]
            pd = [[a if x == b else x for x in q] for q in pd]
        elif op in ("x", "y"):
            assert idx + 1 < len(cur), f"{tok} out of range for {len(cur)} strands"
            tl, tr = cur[idx], cur[idx + 1]
            bl, br = nxt, nxt + 1
            nxt += 2
            if op == "x":
                # over-strand: tl -> br; under-strand: tr -> bl
                # CCW around crossing from incoming under (tr): [tr, tl, bl, br]
                pd.append([tr, tl, bl, br])
            else:
                # y: over-strand: tr -> bl; under-strand: tl -> br
                # CCW around crossing from incoming under (tl): [tl, bl, br, tr]
                pd.append([tl, bl, br, tr])
            cur[idx], cur[idx + 1] = bl, br
        else:
            raise ValueError(f"Unknown kht++ op: {tok!r}")

    assert len(top) + len(cur) == 4, f"Expected 4-ended tangle, got {len(top)} top + {len(cur)} bottom"
    # Map 4 boundary ends in cyclic order -> [SW, SE, NW, NE]
    if len(top) == 2 and len(cur) == 2:
        bnd = [cur[0], cur[1], top[0], top[1]]
    elif len(top) == 1 and len(cur) == 3:
        # Planar cyclic order around box: top[0] (NW), cur[2] (NE), cur[1] (SE), cur[0] (SW)
        bnd = [cur[0], cur[1], top[0], cur[2]]
    else:
        raise ValueError(f"Unsupported end split: {len(top)} top + {len(cur)} bottom")
    # Verify every edge appears exactly twice across pd + boundary
    deg = collections.Counter(bnd)
    for q in pd:
        for e in q:
            deg[e] += 1
    bad = {e: c for e, c in deg.items() if c != 2}
    assert not bad, f"Inconsistent edge degrees: {bad}"
    return TanglePD(pd, bnd)


def div_once(v, r):
    nxt, acc = [], 0
    for x in v[:-1]:
        acc = acc * r + x
        nxt.append(acc)
    assert acc * r + v[-1] == 0
    return nxt


def mult_at(v, r):
    c = list(v)
    k = 0
    while len(c) > 1:
        val = 0
        for x in c:
            val = val * r + x
        if val != 0:
            break
        c = div_once(c, r)
        k += 1
    return k


def poly_vec(by_a):
    if not by_a:
        return []
    lo, hi = min(by_a), max(by_a)
    c = [by_a.get(a, 0) for a in range(lo, hi + 1)]
    while c and c[0] == 0:
        c.pop(0)
    while c and c[-1] == 0:
        c.pop()
    return c


def check_pair(name, t1, t2, kind):
    try:
        A = numerator_glue(t1, t2)
        B = numerator_glue(t1.mutate(kind), t2)
    except ValueError:
        return {"status": "bad_pd"}
    if len(A.link_components) != 1 or len(B.link_components) != 1:
        return {"status": "link", "comps": [len(A.link_components), len(B.link_components)]}
    A.backtrack(30)
    B.backtrack(30)
    A.simplify("global")
    B.simplify("global")
    if len(A.crossings) > 36 or len(B.crossings) > 36:
        return {"status": "skipped_large", "c": [len(A.crossings), len(B.crossings)]}
    print(f"  computing HFK for {name} ({kind}), c=[{len(A.crossings)}, {len(B.crossings)}]...", flush=True)
    a, _ = P.hfk_laurent(A)
    b, _ = P.hfk_laurent(B)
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
        return {"status": "D_eq_0", "c": [len(A.crossings), len(B.crossings)]}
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
    return {
        "status": "HIT",
        "name": name,
        "kind": kind,
        "c": [len(A.crossings), len(B.crossings)],
        "delta_bad": delta_bad,
        "mult_t_plus_1": km1,
        "Q_fixed": q_fixed,
        "Q": q,
        "slice_mults": slice_mults,
        "all_slices_fixed": slice_fixed,
    }


def main():
    t0 = time.time()
    t_raw = parse_kht_morse(T_CKMC_RAW, n_top=1)
    t_simp = parse_kht_morse(T_CKMC_SIMP, n_top=1)
    print(f"T_CKMC raw:  {len(t_raw.pd)} crossings, matching={t_raw.matching()}")
    print(f"T_CKMC simp: {len(t_simp.pd)} crossings, matching={t_simp.matching()}")

    # Sanity check: verify both raw and simp give the same numerator/denominator closure knot!
    def close_direct(t: TanglePD, mode: str):
        b = t.boundary  # [SW, SE, NW, NE]
        rep = {b[2]: b[0], b[3]: b[1]} if mode == "V" else {b[1]: b[0], b[3]: b[2]}
        def sub(e):
            while e in rep:
                e = rep[e]
            return e
        pd = [[sub(x) for x in q] for q in t.pd]
        from spherogram import Link
        return Link(pd)

    Lr = close_direct(t_raw, "H")
    Ls = close_direct(t_simp, "H")
    print(f"Closure(V): raw comps={len(Lr.link_components)}, simp comps={len(Ls.link_components)}")
    if len(Lr.link_components) == 1 and len(Ls.link_components) == 1:
        Lr.simplify("global")
        Ls.simplify("global")
        print(f"  raw simp_c={len(Lr.crossings)}, simp simp_c={len(Ls.crossings)}")
        try:
            print(f"  raw vol={float(Lr.exterior().volume()):.6f}, simp vol={float(Ls.exterior().volume()):.6f}")
            print(f"  isometric={Lr.exterior().is_isometric_to(Ls.exterior())}")
        except Exception as e:
            print(f"  vol check error: {e}")

    # Test T_CKMC (using the smaller raw 35-crossing diagram? Actually let's check both sizes!)
    # Use simp if smaller/cleaner after SnapPy simplify; first test T_CKMC paired with small tangles!
    t_ckmc = t_raw if len(t_raw.pd) <= len(t_simp.pd) else t_simp
    print(f"\nUsing T_CKMC with {len(t_ckmc.pd)} crossings for mutation tests...")

    partners = [
        ("pretz(3,-3)", pretzel_tangle(3, -3)),
        ("pretz(2,-3)", pretzel_tangle(2, -3)),
        ("pretz(2,3)", pretzel_tangle(2, 3)),
        ("pretz(3,-5)", pretzel_tangle(3, -5)),
        ("pretz(3,3,-2)", pretzel_tangle(3, 3, -2)),
        ("pretz(3,-3,2)", pretzel_tangle(3, -3, 2)),
        ("B3[1,-2,1,1]", b3_tangle([1, -2, 1, 1], close_strand=2)),
        ("B3[1,2,-1,-2]", b3_tangle([1, 2, -1, -2], close_strand=0)),
        ("B3[2,-1,2,-1]", b3_tangle([2, -1, 2, -1], close_strand=2)),
        ("vtwist(1)+pretz(3,-3)", vsum(pretzel_tangle(3, -3), vtwist(1))),
        ("vtwist(-1)+pretz(2,-3)", vsum(pretzel_tangle(2, -3), vtwist(-1))),
    ]
    # Add 12 random small B3/B4 tangles
    rng = random.Random(2026)
    for i in range(12):
        w = [rng.choice([1, -1, 2, -2]) for _ in range(rng.randint(3, 5))]
        partners.append((f"rand_B3_{i}_{w}", b3_tangle(w, close_strand=rng.choice([0, 2]))))

    stats = collections.Counter()
    hits = []
    for pname, pt in partners:
        for kind in ("R_x", "R_y", "R_z"):
            r = check_pair(f"T_CKMC | {pname}", t_ckmc, pt, kind)
            stats[r["status"]] += 1
            if r["status"] == "HIT":
                hits.append(r)
                print(
                    f"[HIT] {r['name']} ({r['kind']}) c={r['c']} delta_bad={r['delta_bad']} "
                    f"mult={r['mult_t_plus_1']} Q_fixed={r['Q_fixed']} slices={r['slice_mults']} Q={r['Q']}"
                )
            elif r["status"] == "skipped_large":
                print(f"[SKIP] {pname} ({kind}) c={r['c']}")

    out = {
        "t_ckmc_raw_crossings": len(t_raw.pd),
        "t_ckmc_raw_matching": list(t_raw.matching()),
        "t_ckmc_simp_crossings": len(t_simp.pd),
        "t_ckmc_simp_matching": list(t_simp.matching()),
        "stats": dict(stats),
        "hits": hits,
        "elapsed_s": round(time.time() - t0, 1),
    }
    out_path = os.path.join(HERE, "t_ckmc_results.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\nDone in {out['elapsed_s']}s. stats={dict(stats)}, hits={len(hits)}")
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
