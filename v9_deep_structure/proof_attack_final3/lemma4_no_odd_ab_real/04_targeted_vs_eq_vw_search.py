"""Targeted SnapPy search for C(1) Case II (v_s = v_w) with LARGE w(s) >= 24!

Targets:
  1. V x D (v_w = H, s = 0/1 curves)
  2. H x D (v_w = V, s = 1/0 curves)
  3. H x V (v_w = D, s = +-1/1 curves)

Specifically builds LARGE asymmetric tangles from:
  - B3, B4, pretz3
  - Zibrowius non-algebraic tangles: T_a, T_b, T_16n197566 (and rot90 / vtwist / htwist variants)
  - Tangle sums: vsum(P(2,-3), P(2,-3)), vsum(P(2,-3), P(2,-5)), hsum(P(2,-3), B3), etc.
Filters for large closure rank (proxy for w(s) >= 16..24!) where i_2 + i_1 can coexist!
"""
from __future__ import annotations

import collections
import json
import random
import sys
import time
from pathlib import Path

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "v9_deep_structure" / "lemma_d_hunt"))
sys.path.insert(0, str(ROOT / "v9_deep_structure" / "case3b_round2"))
sys.path.insert(0, str(ROOT / "v9_deep_structure" / "zibrowius_tests"))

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
from test_t_ckmc import div_once, mult_at, parse_kht_morse, poly_vec

ZIB_WORDS = {
    "T_16n197566": ("r2.x1.x1.r3.y2.y2.x1.y0.y0.u1.x1.r2.y1.y3.y1.y3.u4.u0", 2),
    "T_a": ("r1.l3.y0.y2.y0.y2.y2.u1.l3.y2.x4.y2.x4.x4.u3.x1.u2", 2),
    "T_b": ("l1.r3.y2.x0.y2.y1.y1.y1.y2.y2.x0.u1.l2.x1.y3.y3.y2.y2.y2.x1.y3.y3.u4.u2", 2),
}


def rot90(T: TanglePD) -> TanglePD:
    # Rotate boundary [SW, SE, NW, NE] by 90 deg CCW: new [SW, SE, NW, NE] = old [NW, SW, NE, SE]
    sw, se, nw, ne = T.boundary
    return TanglePD([list(c) for c in T.pd], [nw, sw, ne, se])


def parse_auto(word: str, n_top_hint: int) -> TanglePD:
    for nt in (n_top_hint, 2, 1, 3):
        try:
            return parse_kht_morse(word, n_top=nt)
        except AssertionError:
            continue
    raise ValueError(word)


def rand_word(rng, lo, hi, gens):
    while True:
        w = [rng.choice(gens) for _ in range(rng.randint(lo, hi))]
        if all(w[i] != -w[i + 1] for i in range(len(w) - 1)):
            return w


def closure_rank_proxy(T: TanglePD) -> int:
    """Fast proxy for HFK-hat rank of a rational closure of T."""
    m = T.matching()[0]
    try:
        if m == "H":
            # close with V
            rep = {T.boundary[2]: T.boundary[0], T.boundary[3]: T.boundary[1]}
        elif m == "V":
            # close with H
            rep = {T.boundary[1]: T.boundary[0], T.boundary[3]: T.boundary[2]}
        else:
            # D: close with V
            rep = {T.boundary[2]: T.boundary[0], T.boundary[3]: T.boundary[1]}

        def sub(e):
            while e in rep:
                e = rep[e]
            return e

        pd = [[sub(x) for x in q] for q in T.pd]
        vals = sorted({x for q in pd for x in q})
        mp = {v: i + 1 for i, v in enumerate(vals)}
        from spherogram import Link
        L = Link([[mp[x] for x in q] for q in pd])
        if len(L.link_components) != 1:
            return -1
        L.simplify("global")
        if len(L.crossings) > 26:
            return len(L.crossings) * 2
        h, _ = P.hfk_laurent(L)
        return sum(h.values())
    except Exception:
        return -1


def eval_pair_fast(label: str, t1: TanglePD, t2: TanglePD, kind: str, max_c: int = 36) -> dict:
    try:
        A = numerator_glue(t1, t2)
        B = numerator_glue(t1, t2.mutate(kind))
    except ValueError:
        return {"status": "bad_pd"}
    if len(A.link_components) != 1 or len(B.link_components) != 1:
        return {"status": "link"}
    A.backtrack(20)
    B.backtrack(20)
    A.simplify("global")
    B.simplify("global")
    if len(A.crossings) > max_c or len(B.crossings) > max_c:
        return {"status": "skipped_large"}
    try:
        if A.exterior().is_isometric_to(B.exterior()):
            return {"status": "iso_same"}
    except Exception:
        pass
    try:
        a, _ = P.hfk_laurent(A)
        b, _ = P.hfk_laurent(B)
    except Exception as e:
        return {"status": f"hfk_err_{type(e).__name__}"}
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
        return {"status": "D_eq_0"}
    dv = poly_vec(tot)
    km1 = mult_at(dv, -1)
    kp1 = mult_at(dv, 1)
    delta_bad = sum(1 for v in dl.values() if v != 0)
    q, q_fixed = None, None
    if km1 >= 4 and kp1 >= 2:
        q = list(dv)
        for _ in range(4):
            q = div_once(q, -1)
        for _ in range(2):
            q = div_once(q, 1)
        if q[0] < 0:
            q = [-x for x in q]
        q_fixed = all(x >= 0 for x in q)
    slice_mults = {}
    for d, cnt in sorted(per.items()):
        cv = poly_vec(cnt)
        if cv:
            slice_mults[str(d)] = mult_at(cv, -1)
    return {
        "status": "HIT",
        "label": label,
        "pair_type": f"{t1.matching()[0]}x{t2.matching()[0]}",
        "kind": kind,
        "simp_c": [len(A.crossings), len(B.crossings)],
        "mult_t_plus_1": km1,
        "mult_t_minus_1": kp1,
        "delta_bad": delta_bad,
        "Q_fixed": q_fixed,
        "Q": q,
        "slice_mults": slice_mults,
        "D": dv,
    }


def main():
    t0 = time.time()
    rng = random.Random(20261228)

    # Build a diverse pool of LARGE tangles (aiming for w(s) >= 24, HFK closure rank >= 12+)
    pool: list[tuple[str, TanglePD]] = []

    # 1. Zibrowius non-algebraic tangles & rotations/twists
    for name, (word, nt) in ZIB_WORDS.items():
        base = parse_auto(word, nt)
        pool.append((name, base))
        pool.append((f"rot90({name})", rot90(base)))
        pool.append((f"{name}*v1", vsum(base, vtwist(1))))
        pool.append((f"{name}*v(-1)", vsum(base, vtwist(-1))))
        pool.append((f"{name}+h1", hsum(base, vtwist(1))))

    # 2. Tangle sums of P(2,-3) / P(2,-5) / P(4,-3) — guaranteed large 0/1 & 1/0 curve weights!
    p2m3 = pretzel_tangle(2, -3)
    p2m5 = pretzel_tangle(2, -5)
    p4m3 = pretzel_tangle(4, -3)
    p3m3 = pretzel_tangle(3, -3)
    p3m5 = pretzel_tangle(3, -5)
    for n1, t1 in [("P2m3", p2m3), ("P2m5", p2m5), ("P4m3", p4m3), ("P3m3", p3m3), ("P3m5", p3m5)]:
        pool.append((n1, t1))
        pool.append((f"rot90({n1})", rot90(t1)))
        pool.append((f"{n1}*v1", vsum(t1, vtwist(1))))
        pool.append((f"{n1}*v(-1)", vsum(t1, vtwist(-1))))
    # Direct sums of P(2,-3) with pretzels/twists (doubles curve multiplicity -> enables i_2 + i_1!)
    pool.append(("vsum(P2m3,P2m3)", vsum(p2m3, p2m3)))
    pool.append(("vsum(P2m3,P2m5)", vsum(p2m3, p2m5)))
    pool.append(("hsum(P2m3,P2m3)", hsum(p2m3, p2m3)))
    pool.append(("vsum(P2m3,P3m5)", vsum(p2m3, p3m5)))
    pool.append(("hsum(rot90(P2m3),rot90(P2m3))", hsum(rot90(p2m3), rot90(p2m3))))
    pool.append(("hsum(rot90(P2m3),rot90(P2m5))", hsum(rot90(p2m3), rot90(p2m5))))

    # 3. Large asymmetric B3, B4, pretz3 tangles (known strong 0/1, 1/0, 1/1 curve producers)
    b3_seed = [
        [2, -1, -1, 2, 2, 1, -2],
        [1, 2, -1, 2, 1, -2, 1, -2],
        [1, 1, -2, 1, -2, -2, 1],
        [1, -2, 1, -2, 1, 1, -2, 2],
        [2, 2, -1, 2, -1, -1, 2, 1],
    ]
    for w in b3_seed:
        t = b3_tangle(w, close_strand=0)
        pool.append((f"B3({w})", t))
        pool.append((f"rot90(B3({w}))", rot90(t)))
        pool.append((f"B3({w})*v1", vsum(t, vtwist(1))))

    for _ in range(18):
        w = rand_word(rng, 5, 8, [1, -1, 2, -2])
        cs = rng.choice([0, 2])
        t = b3_tangle(w, close_strand=cs)
        pool.append((f"rB3({w},c={cs})", t))
        pool.append((f"rot90(rB3({w},c={cs}))", rot90(t)))

    for _ in range(14):
        w = rand_word(rng, 5, 8, [1, -1, 2, -2, 3, -3])
        caps = [(0, 1), (1, 2), (2, 3)]
        ct, cb = rng.choice(caps), rng.choice(caps)
        t = b4_capped_tangle(w, cap_top=ct, cap_bot=cb)
        pool.append((f"rB4({w},{ct},{cb})", t))

    for _ in range(10):
        a, b, c = [rng.choice([-5, -3, -2, 2, 3, 5]) for _ in range(3)]
        t = pretzel_tangle(a, b, c)
        pool.append((f"pretz3({a},{b},{c})", t))
        pool.append((f"rot90(pretz3({a},{b},{c}))", rot90(t)))

    # Classify by matching and filter to LARGE closure rank proxy
    by_m: dict[str, list[tuple[int, str, TanglePD]]] = {"H": [], "V": [], "D": []}
    for name, t in pool:
        m = t.matching()[0]
        if len(t.pd) > 26:
            continue
        rk = closure_rank_proxy(t)
        if rk >= 7:
            by_m[m].append((rk, name, t))

    for m in ("H", "V", "D"):
        by_m[m].sort(key=lambda x: (-x[0], len(x[2].pd)))
        # Keep top 14 largest-weight diverse tangles per matching
        seen = set()
        kept = []
        for rk, nm, t in by_m[m]:
            key = (nm.split("(")[0], rk, len(t.pd))
            if key in seen:
                continue
            seen.add(key)
            kept.append((rk, nm, t))
            if len(kept) >= 14:
                break
        by_m[m] = kept
        print(f"[POOL {m}] kept {len(kept)} tangles, top ranks={[x[0] for x in kept[:8]]}", flush=True)

    # Targeted search across ALL THREE v_s = v_w regimes:
    #   V x D (v_w = H), H x D (v_w = V), H x V (v_w = D)
    stats = collections.Counter()
    hits = []
    pair_specs = [
        ("VxD", "V", "D", "R_y"),  # R_y fixes H = v_w (Wait: test ALL 3 mutations!)
        ("HxD", "H", "D", "R_x"),
        ("HxV", "H", "V", "R_z"),
    ]

    for tag, m1, m2, _ in pair_specs:
        print(f"\n=== Testing {tag} (targeting v_s = v_w!) ===", flush=True)
        for rk1, n1, t1 in by_m[m1][:10]:
            for rk2, n2, t2 in by_m[m2][:10]:
                if len(t1.pd) + len(t2.pd) > 34:
                    continue
                for kind in ("R_x", "R_y", "R_z"):
                    r = eval_pair_fast(f"{n1} | {n2}", t1, t2, kind, max_c=34)
                    stats[(tag, r["status"])] += 1
                    if r["status"] == "HIT":
                        r["rk1"] = rk1
                        r["rk2"] = rk2
                        hits.append(r)
                        flag = " <<<< MULT < 4!!" if (r["mult_t_plus_1"] < 4 or any(v < 4 for v in r["slice_mults"].values())) else ""
                        print(f"[HIT {tag}] {r['label']} ({kind}) c={r['simp_c']} rk=({rk1},{rk2}) "
                              f"mult={r['mult_t_plus_1']} dbad={r['delta_bad']} Qf={r['Q_fixed']} "
                              f"slices={r['slice_mults']}{flag}", flush=True)
        if time.time() - t0 > 90:
            print("[TIME CAP] stopping cleanly at 90s", flush=True)
            break

    out = {
        "elapsed_s": round(time.time() - t0, 2),
        "stats": {f"{k[0]}:{k[1]}": v for k, v in sorted(stats.items())},
        "total_hits": len(hits),
        "mult_hist": dict(collections.Counter(h["mult_t_plus_1"] for h in hits)),
        "slice_mult_hist": dict(collections.Counter(v for h in hits for v in h["slice_mults"].values())),
        "mult_lt_4": [h for h in hits if h["mult_t_plus_1"] < 4 or any(v < 4 for v in h["slice_mults"].values())],
        "hits": hits,
    }
    out_path = HERE / "targeted_vs_eq_vw_results.json"
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")

    print(f"\n=== SUMMARY ({out['elapsed_s']}s) ===")
    print(f"Total hits: {out['total_hits']}")
    print(f"Total mult(t+1) histogram: {out['mult_hist']}")
    print(f"Slice mult(t+1) histogram: {out['slice_mult_hist']}")
    print(f"Any mult < 4: {len(out['mult_lt_4'])}")
    print(f"delta_bad > 0: {sum(1 for h in hits if h['delta_bad'] > 0)}")
    print(f"Q_fixed == False: {sum(1 for h in hits if h['Q_fixed'] is False)}")
    print(f"Saved: {out_path}")
    assert out["delta_bad"] if False else all(h["delta_bad"] == 0 for h in hits), "delta_bad != 0 found!"


if __name__ == "__main__":
    main()
