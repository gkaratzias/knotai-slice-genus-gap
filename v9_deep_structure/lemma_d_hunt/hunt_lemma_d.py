"""Targeted counterexample hunt for Missing Lemma D:
    Does (t + 1)^4 | D(t) hold for ALL 4-strand Conway mutant knots?
Tests:
  - Mixed-sign 3-strand braid tangles B3(w) (1 strand closed around outside -> 4-ended tangle)
  - 2-strand odd/odd and even/odd pretzel tangles T(3,-5), T(3,-7), T(5,-7), T(3,-3), T(2,-3), ...
  - 3-strand pretzel tangles T(p, q, r) (odd,odd,odd gives diagonal matching D!)
  - ALL 3 strand-connectivity matching pairs: {H, V}, {H, D}, {V, D}
  - ALL 3 Klein-4 mutations: R_z, R_x, R_y
  - Checks Zibrowius delta-invariance (up to mirror) on every pair to verify valid mutation!
  - Tracks delta-thickness TH = max(delta) - min(delta) and mult(t+1).
"""
from __future__ import annotations

import json
import random
import time
from collections import Counter, defaultdict
from pathlib import Path

import snappy
import sympy as sp
from spherogram import Link

OUT = Path(__file__).with_name("hunt_lemma_d_results.json")


class TanglePD:
    """Simple 4-ended tangle represented by a list of PD quads and 4 boundary edge IDs
    in order [SW, SE, NW, NE] = [0, 1, 2, 3].
    (Mapping to Zibrowius cyclic order: 1=NW(2), 2=SW(0), 3=SE(1), 4=NE(3).)
    """

    def __init__(self, pd: list[list[int]], boundary: list[int]):
        self.pd = [list(q) for q in pd]
        self.boundary = list(boundary)  # [SW, SE, NW, NE]

    def max_edge(self) -> int:
        mx = max(self.boundary) if self.boundary else 0
        for q in self.pd:
            if q:
                mx = max(mx, max(q))
        return mx

    def relabel(self, offset: int) -> "TanglePD":
        return TanglePD(
            [[x + offset for x in q] for q in self.pd],
            [x + offset for x in self.boundary],
        )

    def rotate_ccw(self, k: int = 1) -> "TanglePD":
        # CCW: SW(0) -> SE(1) -> NE(3) -> NW(2) -> SW(0)
        # New [SW, SE, NW, NE] gets old [NW, SW, NE, SE] = [2, 0, 3, 1]
        b = list(self.boundary)
        for _ in range(k % 4):
            b = [b[2], b[0], b[3], b[1]]
        return TanglePD(self.pd, b)

    def mutate(self, kind: str) -> "TanglePD":
        # [SW, SE, NW, NE] = [0, 1, 2, 3]
        b = self.boundary
        if kind == "R_z":
            # 180 deg in plane: SW<->NE, SE<->NW, crossings unchanged
            return TanglePD(self.pd, [b[3], b[2], b[1], b[0]])
        elif kind == "R_x":
            # 180 deg around horizontal x-axis: SW<->NW, SE<->NE, crossings flip [q1,q0,q3,q2]
            return TanglePD([[q[1], q[0], q[3], q[2]] for q in self.pd], [b[2], b[3], b[0], b[1]])
        elif kind == "R_y":
            # 180 deg around vertical y-axis: SW<->SE, NW<->NE, crossings flip [q1,q0,q3,q2]
            return TanglePD([[q[1], q[0], q[3], q[2]] for q in self.pd], [b[1], b[0], b[3], b[2]])
        raise ValueError(kind)

    def matching(self) -> tuple[str, int]:
        """Return (matching_type, num_closed_components).
        matching_type in {'H', 'V', 'D'} where in [SW=0, SE=1, NW=2, NE=3]:
          H: (0-1)(2-3)  [Zibrowius (2-3)(4-1)]
          V: (0-2)(1-3)  [Zibrowius (1-2)(3-4)]
          D: (0-3)(1-2)  [Zibrowius (1-3)(2-4)]
        Uses exact (crossing, port) incidence to handle self-loops (R1 kinks).
        """
        ends_by_edge: dict[int, list[tuple[str, int, int]]] = defaultdict(list)
        # node is ('B', slot, 0) for boundary or ('C', ci, port) for crossing port
        for si, e in enumerate(self.boundary):
            ends_by_edge[e].append(("B", si, 0))
        for ci, q in enumerate(self.pd):
            for port, e in enumerate(q):
                ends_by_edge[e].append(("C", ci, port))

        other_end: dict[tuple[str, int, int], tuple[str, int, int]] = {}
        for e, lst in ends_by_edge.items():
            assert len(lst) == 2, f"Edge {e} has degree {len(lst)}: {lst} in {self.boundary} {self.pd}"
            other_end[lst[0]] = lst[1]
            other_end[lst[1]] = lst[0]

        visited: set[tuple[str, int, int]] = set()
        pairs = []
        for si in range(4):
            start = ("B", si, 0)
            if start in visited:
                continue
            visited.add(start)
            cur = other_end[start]
            visited.add(cur)
            while cur[0] == "C":
                _, ci, port = cur
                opp = ("C", ci, (port + 2) % 4)
                visited.add(opp)
                cur = other_end[opp]
                visited.add(cur)
            pairs.append(tuple(sorted((si, cur[1]))))

        closed = 0
        for node in other_end:
            if node in visited:
                continue
            closed += 1
            cur = node
            while cur not in visited:
                visited.add(cur)
                nxt = other_end[cur]
                if nxt in visited:
                    break
                visited.add(nxt)
                assert nxt[0] == "C"
                cur = ("C", nxt[1], (nxt[2] + 2) % 4)

        ps = tuple(sorted(pairs))
        if ps == ((0, 1), (2, 3)):
            return "H", closed
        if ps == ((0, 2), (1, 3)):
            return "V", closed
        if ps == ((0, 3), (1, 2)):
            return "D", closed
        raise ValueError(f"Unexpected matching {ps}")


def hsum(t1: TanglePD, t2: TanglePD) -> TanglePD:
    """Horizontal sum: glue t1's [SE, NE] to t2's [SW, NW]."""
    a = t1.relabel(0)
    b = t2.relabel(a.max_edge() + 1)
    # Identify a.SE (1) == b.SW (0), a.NE (3) == b.NW (2)
    rep = {b.boundary[0]: a.boundary[1], b.boundary[2]: a.boundary[3]}
    def sub(e):
        while e in rep:
            e = rep[e]
        return e
    pd = [[sub(x) for x in q] for q in (a.pd + b.pd)]
    bnd = [sub(a.boundary[0]), sub(b.boundary[1]), sub(a.boundary[2]), sub(b.boundary[3])]
    return TanglePD(pd, bnd)


def vsum(t1: TanglePD, t2: TanglePD) -> TanglePD:
    """Vertical sum: t1 on top, t2 on bottom; glue t1's [SW, SE] to t2's [NW, NE]."""
    a = t1.relabel(0)
    b = t2.relabel(a.max_edge() + 1)
    rep = {b.boundary[2]: a.boundary[0], b.boundary[3]: a.boundary[1]}
    def sub(e):
        while e in rep:
            e = rep[e]
        return e
    pd = [[sub(x) for x in q] for q in (a.pd + b.pd)]
    bnd = [sub(b.boundary[0]), sub(b.boundary[1]), sub(a.boundary[2]), sub(a.boundary[3])]
    return TanglePD(pd, bnd)


def numerator_glue(t1: TanglePD, t2: TanglePD) -> Link:
    """Glue t1 and t2 along their shared boundary: SW-SW, SE-SE, NW-NW, NE-NE
    Wait: numerator closure of (t1 + t2) glues NW1-NE2, SW1-SE2, NE1-NW2, SE1-SW2!
    That matches gluing t1's [SW,SE,NW,NE] to t2's [SE,SW,NE,NW] (reflection across yz plane)!
    """
    s = hsum(t1, t2)
    # Numerator closure: connect NW(2)-NE(3) and SW(0)-SE(1)
    rep = {s.boundary[3]: s.boundary[2], s.boundary[1]: s.boundary[0]}
    def sub(e):
        while e in rep:
            e = rep[e]
        return e
    pd = [[sub(x) for x in q] for q in s.pd]
    # Relabel edges to 1..N
    vals = sorted({x for q in pd for x in q})
    mp = {v: i + 1 for i, v in enumerate(vals)}
    return Link([[mp[x] for x in q] for q in pd])


def vtwist(p: int) -> TanglePD:
    """Vertical twist box with p crossings (p > 0 or p < 0)."""
    assert p != 0
    # Start with strands [SW=1, SE=2, NW=3, NE=4] going bottom->top
    # Single crossing swapping two vertical strands:
    # Pos: [bl, br, tr, tl] ; Neg: [br, tr, tl, bl]
    k = abs(p)
    b0, b1 = 1, 2
    cur = 3
    pd = []
    lb, rb = b0, b1
    for _ in range(k):
        lt, rt = cur, cur + 1
        cur += 2
        if p > 0:
            pd.append([lb, rb, rt, lt])
        else:
            pd.append([rb, rt, lt, lb])
        lb, rb = lt, rt
    return TanglePD(pd, [b0, b1, lb, rb])


def pretzel_tangle(*ps: int) -> TanglePD:
    t = vtwist(ps[0])
    for p in ps[1:]:
        t = hsum(t, vtwist(p))
    return t


def b3_tangle(word: list[int], close_strand: int = 2) -> TanglePD:
    """3-strand braid word in {1, -1, 2, -2} (generators sigma_1, sigma_2).
    Closes strand `close_strand` (0 or 2) from top to bottom on the outside,
    producing a genuine non-algebraic 4-ended tangle!
    """
    # Bottom ends: 1, 2, 3
    cur = [1, 2, 3]
    nxt = 4
    pd = []
    for g in word:
        i = abs(g) - 1  # 0 or 1
        lb, rb = cur[i], cur[i + 1]
        lt, rt = nxt, nxt + 1
        nxt += 2
        if g > 0:
            pd.append([lb, rb, rt, lt])
        else:
            pd.append([rb, rt, lt, lb])
        cur[i], cur[i + 1] = lt, rt
    bot = [1, 2, 3]
    top = cur
    # Close strand `close_strand`: identify top[close_strand] with bot[close_strand]
    rep = {top[close_strand]: bot[close_strand]}
    def sub(e):
        while e in rep:
            e = rep[e]
        return e
    rem = [i for i in range(3) if i != close_strand]
    bnd = [sub(bot[rem[0]]), sub(bot[rem[1]]), sub(top[rem[0]]), sub(top[rem[1]])]
    pd = [[sub(x) for x in q] for q in pd]
    return TanglePD(pd, bnd)


def b4_capped_tangle(word: list[int], cap_top: tuple[int, int] = (2, 3), cap_bot: tuple[int, int] = (2, 3)) -> TanglePD:
    """4-strand braid with one cap on top and one cap on bottom -> genuine 4-ended tangle!"""
    cur = [1, 2, 3, 4]
    nxt = 5
    pd = []
    for g in word:
        i = abs(g) - 1
        lb, rb = cur[i], cur[i + 1]
        lt, rt = nxt, nxt + 1
        nxt += 2
        if g > 0:
            pd.append([lb, rb, rt, lt])
        else:
            pd.append([rb, rt, lt, lb])
        cur[i], cur[i + 1] = lt, rt
    bot = [1, 2, 3, 4]
    top = cur
    rep = {}
    def find(x):
        while x in rep:
            x = rep[x]
        return x
    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            rep[rb] = ra
    union(top[cap_top[0]], top[cap_top[1]])
    union(bot[cap_bot[0]], bot[cap_bot[1]])
    b_rem = [i for i in range(4) if i not in cap_bot]
    t_rem = [i for i in range(4) if i not in cap_top]
    bnd = [find(bot[b_rem[0]]), find(bot[b_rem[1]]), find(top[t_rem[0]]), find(top[t_rem[1]])]
    pd = [[find(x) for x in q] for q in pd]
    return TanglePD(pd, bnd)


def poly_mult_check(ra: dict, rb: dict) -> dict | None:
    """Check Delta P(t, d) and total D(t) = sum_d Delta P(t, d)."""
    da: dict[int, int] = defaultdict(int)
    db: dict[int, int] = defaultdict(int)
    dda: dict[int, int] = defaultdict(int)
    ddb: dict[int, int] = defaultdict(int)
    delta_a: dict[tuple[int, int], int] = defaultdict(int)
    delta_b: dict[tuple[int, int], int] = defaultdict(int)
    for (a, m), v in ra.items():
        da[a] += v
        dda[m - a] += v
        delta_a[(a, m - a)] += v
    for (a, m), v in rb.items():
        db[a] += v
        ddb[m - a] += v
        delta_b[(a, m - a)] += v

    # Check Zibrowius delta-invariance (raw or mirrored delta -> -delta)
    zib_raw = (dict(dda) == dict(ddb))
    zib_mir = (dict(dda) == {-k: v for k, v in ddb.items()})

    diffs = {a: da.get(a, 0) - db.get(a, 0) for a in set(da) | set(db)}
    diffs = {a: v for a, v in diffs.items() if v != 0}
    if not diffs:
        return None
    min_a, max_a = min(diffs), max(diffs)
    t = sp.Symbol("t")
    poly = sp.Poly(sum(v * t ** (a - min_a) for a, v in diffs.items()), t, domain="ZZ")

    def mult(fac):
        q = sp.Poly(fac, t, domain="ZZ")
        cur = poly
        k = 0
        while True:
            quo, rem = sp.div(cur, q, domain="ZZ")
            if rem.is_zero:
                k += 1
                cur = quo
            else:
                return k

    m_p1 = mult(t + 1)
    m_m1 = mult(t - 1)
    th = max(dda) - min(dda)
    # Check Alexander polynomial equality
    def alex(r):
        c: dict[int, int] = defaultdict(int)
        for (a, m), v in r.items():
            c[a] += v if (m % 2 == 0) else -v
        c = {a: v for a, v in c.items() if v != 0}
        if not c:
            return {}
        if c[max(c)] < 0:
            c = {a: -v for a, v in c.items()}
        return dict(sorted(c.items()))

    return {
        "range": [min_a, max_a],
        "vec": [diffs.get(a, 0) for a in range(min_a, max_a + 1)],
        "mult_t_plus_1": m_p1,
        "mult_t_minus_1": m_m1,
        "th": th,
        "zib_raw": zib_raw,
        "zib_mir": zib_mir,
        "same_alex": (alex(ra) == alex(rb)),
        "same_rank": (sum(ra.values()) == sum(rb.values())),
        "total_rank": sum(ra.values()),
    }


def main() -> None:
    t0 = time.time()
    rng = random.Random(20261227)

    # Sanity check: pretzel T(2,-3) + T(2,-3) vs rotated (11n34/11n42) and T(2,-3)+T(3,-3)
    print("=== Sanity check ===", flush=True)
    for label, t1, t2 in [
        ("T(2,-3)+T(3,-3)", pretzel_tangle(2, -3), pretzel_tangle(3, -3)),
        ("T(3,-3,3)+T(2,-3)", pretzel_tangle(3, -3, 3), pretzel_tangle(2, -3)),
        ("T(2,-3)+T(2,-3).rot", pretzel_tangle(2, -3), pretzel_tangle(2, -3).rotate_ccw(1)),
    ]:
        m1, c1 = t1.matching()
        m2, c2 = t2.matching()
        L1 = numerator_glue(t1, t2)
        print(f"  {label}: m1={m1}(c={c1}) m2={m2}(c={c2}) comps={len(L1.link_components)} cr={len(L1.crossings)}", flush=True)
        for mut in ("R_z", "R_x", "R_y"):
            Lm = numerator_glue(t1.mutate(mut), t2)
            if len(Lm.link_components) != 1 or len(L1.link_components) != 1:
                continue
            h1 = L1.knot_floer_homology()
            h2 = Lm.knot_floer_homology()
            r1 = {(int(a), int(m)): int(v) for (a, m), v in h1["ranks"].items()}
            r2 = {(int(a), int(m)): int(v) for (a, m), v in h2["ranks"].items()}
            res = poly_mult_check(r1, r2)
            if res is not None:
                print(f"    {mut}: mult(t+1)={res['mult_t_plus_1']} th={res['th']} zib={res['zib_raw']}/{res['zib_mir']} alex={res['same_alex']} vec={res['vec']}", flush=True)

    # Build rich pools of genuine 4-ended tangles (0 closed components!)
    pretzels_2 = [
        ("P(3,-5)", pretzel_tangle(3, -5)),
        ("P(3,-7)", pretzel_tangle(3, -7)),
        ("P(5,-7)", pretzel_tangle(5, -7)),
        ("P(3,-3)", pretzel_tangle(3, -3)),
        ("P(2,-3)", pretzel_tangle(2, -3)),
        ("P(2,-5)", pretzel_tangle(2, -5)),
        ("P(4,-3)", pretzel_tangle(4, -3)),
        ("P(4,-5)", pretzel_tangle(4, -5)),
        ("P(3,-5)r", pretzel_tangle(3, -5).rotate_ccw(1)),
        ("P(3,-3)r", pretzel_tangle(3, -3).rotate_ccw(1)),
        ("P(2,-3)r", pretzel_tangle(2, -3).rotate_ccw(1)),
        ("P(3,-3,3)", pretzel_tangle(3, -3, 3)),
        ("P(3,-5,3)", pretzel_tangle(3, -5, 3)),
        ("P(3,-3,5)", pretzel_tangle(3, -3, 5)),
        ("P(2,-3,3)", pretzel_tangle(2, -3, 3)),
    ]

    # Generate mixed-sign 3-strand braid tangles B3(w) with 0 closed components
    b3_pool: list[tuple[str, TanglePD, str]] = []
    seen_words = set()
    for length in (4, 5, 6, 7, 8):
        tries = 0
        while tries < 200 and len(b3_pool) < 40 * (length - 3):
            tries += 1
            w = [rng.choice([1, -1, 2, -2]) for _ in range(length)]
            # Avoid immediate inverses and require mixed signs & both generators
            if any(w[i] == -w[i + 1] for i in range(len(w) - 1)):
                continue
            if not (any(x > 0 for x in w) and any(x < 0 for x in w)):
                continue
            if not (any(abs(x) == 1 for x in w) and any(abs(x) == 2 for x in w)):
                continue
            wt = tuple(w)
            if wt in seen_words:
                continue
            seen_words.add(wt)
            t = b3_tangle(w, close_strand=rng.choice([0, 2]))
            m, cl = t.matching()
            if cl != 0:
                continue
            # Also randomly rotate to balance H, V, D!
            t = t.rotate_ccw(rng.randint(0, 3))
            m, cl = t.matching()
            b3_pool.append((f"B3{w}", t, m))

    # Also add some B4 capped tangles (really wild non-algebraic tangles!)
    b4_pool: list[tuple[str, TanglePD, str]] = []
    for _ in range(80):
        length = rng.choice([5, 6, 7, 8])
        w = [rng.choice([1, -1, 2, -2, 3, -3]) for _ in range(length)]
        if any(w[i] == -w[i + 1] for i in range(len(w) - 1)):
            continue
        if not (any(x > 0 for x in w) and any(x < 0 for x in w)):
            continue
        if len({abs(x) for x in w}) < 3:
            continue
        t = b4_capped_tangle(w, cap_top=rng.choice([(1, 2), (2, 3), (0, 1)]), cap_bot=rng.choice([(1, 2), (2, 3), (0, 1)]))
        try:
            m, cl = t.matching()
            if cl != 0:
                continue
            t = t.rotate_ccw(rng.randint(0, 3))
            m, _ = t.matching()
            b4_pool.append((f"B4{w}", t, m))
        except Exception:
            continue

    print(f"\nPool sizes: pretzels={len(pretzels_2)}, B3={len(b3_pool)}, B4={len(b4_pool)}", flush=True)
    print("  B3 matching dist:", Counter(m for _, _, m in b3_pool), flush=True)
    print("  B4 matching dist:", Counter(m for _, _, m in b4_pool), flush=True)

    checked = 0
    nonzero = 0
    bad_zib = 0
    bad_alex = 0
    mult_dist = Counter()
    mult_by_pair = defaultdict(Counter)
    mult_by_mut = defaultdict(Counter)
    th_dist = Counter()
    th_mult = defaultdict(Counter)
    pair_checked = Counter()
    counterexamples = []
    th2_nonzero = []

    def test_pair(name1: str, t1: TanglePD, name2: str, t2: TanglePD, family: str):
        nonlocal checked, nonzero, bad_zib, bad_alex
        m1, c1 = t1.matching()
        m2, c2 = t2.matching()
        if c1 != 0 or c2 != 0 or m1 == m2:
            return
        # Note numerator_glue reflects left-right, which preserves H, V, D!
        mp = "".join(sorted([m1, m2]))  # 'HV', 'DH', 'DV'
        L1 = numerator_glue(t1, t2)
        if len(L1.link_components) != 1:
            return
        # Skip if too many crossings for fast snapPy HFK
        L1s = L1.copy()
        L1s.simplify("basic")
        if len(L1s.crossings) > 19 or len(L1s.crossings) < 8:
            return
        h1_computed = False
        r1 = None
        for mut in ("R_z", "R_x", "R_y"):
            Lm = numerator_glue(t1.mutate(mut), t2)
            if len(Lm.link_components) != 1:
                continue
            Lms = Lm.copy()
            Lms.simplify("basic")
            if len(Lms.crossings) > 20:
                continue
            try:
                if not h1_computed:
                    h1 = L1s.knot_floer_homology()
                    r1 = {(int(a), int(m)): int(v) for (a, m), v in h1["ranks"].items()}
                    h1_computed = True
                h2 = Lms.knot_floer_homology()
                r2 = {(int(a), int(m)): int(v) for (a, m), v in h2["ranks"].items()}
            except Exception:
                continue
            checked += 1
            pair_checked[mp] += 1
            res = poly_mult_check(r1, r2)
            if res is None:
                continue
            if not (res["zib_raw"] or res["zib_mir"]):
                bad_zib += 1
            if not res["same_alex"]:
                bad_alex += 1
            nonzero += 1
            mm = res["mult_t_plus_1"]
            mult_dist[mm] += 1
            mult_by_pair[mp][mm] += 1
            mult_by_mut[mut][mm] += 1
            th_dist[res["th"]] += 1
            th_mult[res["th"]][mm] += 1
            if res["th"] >= 2 and len(th2_nonzero) < 15:
                th2_nonzero.append({
                    "family": family, "t1": name1, "t2": name2, "m1": m1, "m2": m2, "pair": mp,
                    "mut": mut, "cr": len(L1s.crossings), **res,
                })
            if mm < 4:
                rec = {
                    "family": family, "t1": name1, "t2": name2, "m1": m1, "m2": m2, "pair": mp,
                    "mut": mut, "cr": len(L1s.crossings), **res,
                }
                counterexamples.append(rec)
                print(f"\n!!! COUNTEREXAMPLE FOUND !!! {rec}\n", flush=True)

    # 1. B3 x Pretzels (especially odd/odd!)
    print("\n--- Phase 1: B3 x Pretzels ---", flush=True)
    for n1, t1, m1 in b3_pool:
        for n2, t2 in pretzels_2:
            if time.time() - t0 > 90:
                break
            test_pair(n1, t1, n2, t2, "B3xPretzel")
        if time.time() - t0 > 90:
            break
    print(f"  After Phase 1 ({time.time()-t0:.1f}s): checked={checked}, nonzero={nonzero}, bad_zib={bad_zib}, bad_alex={bad_alex}, mult={dict(sorted(mult_dist.items()))}", flush=True)

    # 2. B3 x B3 (random pairs, strongly favoring {V, D}!)
    print("\n--- Phase 2: B3 x B3 (all matchings, esp DV) ---", flush=True)
    by_m = defaultdict(list)
    for item in b3_pool:
        by_m[item[2]].append(item)
    for _ in range(400):
        if time.time() - t0 > 180:
            break
        pair_choice = rng.choice(["DV", "DV", "DV", "DH", "HV"])
        m_a, m_b = pair_choice[0], pair_choice[1]
        if not by_m[m_a] or not by_m[m_b]:
            continue
        n1, t1, _ = rng.choice(by_m[m_a])
        n2, t2, _ = rng.choice(by_m[m_b])
        test_pair(n1, t1, n2, t2, "B3xB3")
    print(f"  After Phase 2 ({time.time()-t0:.1f}s): checked={checked}, nonzero={nonzero}, bad_zib={bad_zib}, bad_alex={bad_alex}, mult={dict(sorted(mult_dist.items()))}", flush=True)

    # 3. B4 x Pretzels and B4 x B3
    print("\n--- Phase 3: B4 x Pretzels / B3 ---", flush=True)
    for n1, t1, m1 in b4_pool:
        if time.time() - t0 > 240:
            break
        for n2, t2 in rng.sample(pretzels_2, min(5, len(pretzels_2))):
            test_pair(n1, t1, n2, t2, "B4xPretzel")
        for n2, t2, m2 in rng.sample(b3_pool, min(4, len(b3_pool))):
            test_pair(n1, t1, n2, t2, "B4xB3")

    summary = {
        "elapsed_s": round(time.time() - t0, 1),
        "checked_mutations": checked,
        "checked_by_matching_pair": dict(sorted(pair_checked.items())),
        "nonzero_D": nonzero,
        "bad_zibrowius_delta": bad_zib,
        "bad_alex": bad_alex,
        "mult_t_plus_1_dist": dict(sorted(mult_dist.items())),
        "mult_by_matching_pair": {k: dict(sorted(v.items())) for k, v in sorted(mult_by_pair.items())},
        "mult_by_mut": {k: dict(sorted(v.items())) for k, v in sorted(mult_by_mut.items())},
        "th_dist_on_nonzero": dict(sorted(th_dist.items())),
        "th_mult_on_nonzero": {str(k): dict(sorted(v.items())) for k, v in sorted(th_mult.items())},
        "counterexamples_count": len(counterexamples),
        "counterexamples": counterexamples[:20],
        "sample_th_ge_2_nonzero": th2_nonzero[:10],
    }
    OUT.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print("\n=== FINAL SUMMARY ===")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
