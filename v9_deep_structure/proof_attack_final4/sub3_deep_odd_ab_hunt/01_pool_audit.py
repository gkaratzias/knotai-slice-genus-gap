"""Build and audit the high-rank asymmetric tangle pool for the 30-46c v_s=v_w sweep.

Checks:
  1. Parsing & matching of T_16n197566, T_a, T_b, T_CKMC + rot90 + v(+-1), h(+-1) twists
  2. Tangle sums of B3, B4, pretz(2,-3), pretz(2,-5) with vtwist(+-1)
  3. Exact closure rank (numerator N(T) or denominator D(T) HFK rank) when fast
  4. Saves pool_audit.json and verifies all PD/matching assertions.
"""
from __future__ import annotations

import collections
import json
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
    pretzel_tangle,
    vsum,
    vtwist,
)
from test_t_ckmc import T_CKMC_RAW, parse_kht_morse

ZIB_WORDS = {
    "T_16n197566": ("r2.x1.x1.r3.y2.y2.x1.y0.y0.u1.x1.r2.y1.y3.y1.y3.u4.u0", 2),
    "T_a": ("r1.l3.y0.y2.y0.y2.y2.u1.l3.y2.x4.y2.x4.x4.u3.x1.u2", 2),
    "T_b": ("l1.r3.y2.x0.y2.y1.y1.y1.y2.y2.x0.u1.l2.x1.y3.y3.y2.y2.y2.x1.y3.y3.u4.u2", 2),
    "T_CKMC": (T_CKMC_RAW, 1),
}


def rot90(T: TanglePD) -> TanglePD:
    sw, se, nw, ne = T.boundary
    return TanglePD([list(c) for c in T.pd], [nw, sw, ne, se])


def htwist(n: int) -> TanglePD:
    """Horizontal twist (1 crossing for n=+-1), obtained by rotating vtwist."""
    return rot90(vtwist(n))


def parse_auto(word: str, n_top_hint: int) -> TanglePD:
    for nt in (n_top_hint, 2, 1, 3):
        try:
            return parse_kht_morse(word, n_top=nt)
        except AssertionError:
            continue
    raise ValueError(f"Could not parse {word}")


def exact_closure_rank(T: TanglePD, max_simp_c: int = 24) -> tuple[int, str, int]:
    """Compute exact HFK-hat rank of a 1-component rational closure of T.

    Uses N(T) for V/D-matching and D(T) for H-matching (fallback to other if 2-comp).
    Returns (rank, mode, simp_crossings). rank == -1 if link/error/too large.
    """
    m = T.matching()[0]
    order = ("D", "N") if m == "H" else ("N", "D")
    from spherogram import Link

    for mode in order:
        if mode == "N":
            rep = {T.boundary[2]: T.boundary[0], T.boundary[3]: T.boundary[1]}
        else:
            rep = {T.boundary[1]: T.boundary[0], T.boundary[3]: T.boundary[2]}

        def sub(e):
            while e in rep:
                e = rep[e]
            return e

        pd = [[sub(x) for x in q] for q in T.pd]
        vals = sorted({x for q in pd for x in q})
        mp = {v: i + 1 for i, v in enumerate(vals)}
        try:
            L = Link([[mp[x] for x in q] for q in pd])
        except Exception:
            continue
        if len(L.link_components) != 1:
            continue
        L.backtrack(15)
        L.simplify("global")
        sc = len(L.crossings)
        if sc > max_simp_c:
            return (-2, mode, sc)
        try:
            h, _ = P.hfk_laurent(L)
            return (sum(h.values()), mode, sc)
        except Exception:
            return (-3, mode, sc)
    return (-1, "none", len(T.pd))


def build_pool() -> list[tuple[str, TanglePD]]:
    pool: list[tuple[str, TanglePD]] = []
    # Core Zibrowius non-algebraic tangles + rot90 + twists
    for name, (word, nt) in ZIB_WORDS.items():
        base = parse_auto(word, nt)
        pool.append((name, base))
        pool.append((f"rot90({name})", rot90(base)))
        if name != "T_CKMC":
            for tw in (1, -1):
                pool.append((f"{name}*v({tw})", vsum(base, vtwist(tw))))
                pool.append((f"{name}+h({tw})", hsum(base, vtwist(tw))))
                pool.append((f"rot90({name})*v({tw})", vsum(rot90(base), vtwist(tw))))
                pool.append((f"rot90({name})+h({tw})", hsum(rot90(base), vtwist(tw))))
        else:
            # Keep T_CKMC compact too
            pool.append((f"{name}*v(1)", vsum(base, vtwist(1))))
            pool.append((f"{name}+h(1)", hsum(base, vtwist(1))))

    # Tangle sums of pretz(2,-3), pretz(2,-5), B3, B4 with vtwist(+-1)
    p2m3 = pretzel_tangle(2, -3)
    p2m5 = pretzel_tangle(2, -5)
    p4m3 = pretzel_tangle(4, -3)
    b3_a = b3_tangle([2, -1, -1, 2, 2, 1, -2], close_strand=0)
    b3_b = b3_tangle([1, 2, -1, 2, 1, -2, 1, -2], close_strand=0)
    b3_c = b3_tangle([1, 1, -2, 1, -2, -2, 1], close_strand=0)
    b4_a = b4_capped_tangle([1, -2, 3, -1, 2, -3, 1], cap_top=(0, 1), cap_bot=(1, 2))
    b4_b = b4_capped_tangle([1, 2, -3, -1, 2, 2, -3, 1], cap_top=(0, 1), cap_bot=(2, 3))

    sums = [
        ("vsum(P2m3,P2m5)", vsum(p2m3, p2m5)),
        ("vsum(P2m3,P2m5)*v(1)", vsum(vsum(p2m3, p2m5), vtwist(1))),
        ("vsum(P2m3,P2m5)*v(-1)", vsum(vsum(p2m3, p2m5), vtwist(-1))),
        ("hsum(P2m3,P2m5)", hsum(p2m3, p2m5)),
        ("vsum(P2m5,P2m5)", vsum(p2m5, p2m5)),
        ("vsum(P2m5,P4m3)", vsum(p2m5, p4m3)),
        ("vsum(B3a,P2m3)", vsum(b3_a, p2m3)),
        ("vsum(B3a,P2m5)", vsum(b3_a, p2m5)),
        ("hsum(B3a,P2m3)", hsum(b3_a, p2m3)),
        ("vsum(B3b,P2m3)", vsum(b3_b, p2m3)),
        ("vsum(B3b,v1)", vsum(b3_b, vtwist(1))),
        ("vsum(B3c,P2m5)", vsum(b3_c, p2m5)),
        ("vsum(B4a,P2m3)", vsum(b4_a, p2m3)),
        ("hsum(B4a,P2m3)", hsum(b4_a, p2m3)),
        ("vsum(B4b,P2m5)", vsum(b4_b, p2m5)),
        ("vsum(B4b,v(-1))", vsum(b4_b, vtwist(-1))),
        ("hsum(rot90(P2m5),rot90(P2m5))", hsum(rot90(p2m5), rot90(p2m5))),
        ("hsum(B3a,B3b)", hsum(b3_a, b3_b)),
        ("vsum(B3a,B3c)", vsum(b3_a, b3_c)),
        ("vsum(T_16n197566,P2m3)", vsum(parse_auto(*ZIB_WORDS["T_16n197566"]), p2m3)),
        ("hsum(T_16n197566,P2m3)", hsum(parse_auto(*ZIB_WORDS["T_16n197566"]), p2m3)),
        ("vsum(T_a,P2m3)", vsum(parse_auto(*ZIB_WORDS["T_a"]), p2m3)),
        ("hsum(T_a,P2m3)", hsum(parse_auto(*ZIB_WORDS["T_a"]), p2m3)),
        ("vsum(T_a,P2m5)", vsum(parse_auto(*ZIB_WORDS["T_a"]), p2m5)),
        ("vsum(T_b,P2m3)", vsum(parse_auto(*ZIB_WORDS["T_b"]), p2m3)),
        ("vsum(B3a,v1)", vsum(b3_a, vtwist(1))),
        ("vsum(B3a,v(-1))", vsum(b3_a, vtwist(-1))),
        ("hsum(B3a,v1)", hsum(b3_a, vtwist(1))),
        ("hsum(B3b,v(-1))", hsum(b3_b, vtwist(-1))),
        ("B3a", b3_a),
        ("rot90(B3a)", rot90(b3_a)),
        ("B3b", b3_b),
        ("rot90(B3b)", rot90(b3_b)),
        ("B4a", b4_a),
        ("rot90(B4a)", rot90(b4_a)),
        ("B4b", b4_b),
        ("rot90(B4b)", rot90(b4_b)),
    ]
    pool.extend(sums)
    return pool


def main():
    t0 = time.time()
    pool = build_pool()
    rows = []
    by_m = collections.Counter()
    for name, t in pool:
        m = t.matching()
        m0 = m[0]
        by_m[m0] += 1
        rk, mode, sc = exact_closure_rank(t, max_simp_c=24)
        rows.append({
            "name": name,
            "c": len(t.pd),
            "matching": list(m),
            "m0": m0,
            "rank": rk,
            "mode": mode,
            "simp_c": sc,
        })
        print(f"{m0}  c={len(t.pd):2d}  sc={sc:2d}  rk={rk:4d} ({mode})  {name}", flush=True)

    assert len(rows) > 30
    assert by_m["H"] > 0 and by_m["V"] > 0 and by_m["D"] > 0
    out = {
        "elapsed_s": round(time.time() - t0, 2),
        "counts": dict(by_m),
        "rows": rows,
    }
    (HERE / "pool_audit.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nSaved pool_audit.json in {out['elapsed_s']}s. counts={dict(by_m)}")


if __name__ == "__main__":
    main()
