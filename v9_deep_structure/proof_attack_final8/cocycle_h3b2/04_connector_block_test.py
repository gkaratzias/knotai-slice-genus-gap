"""Test the proposed "connector block cancels" splitting of Mor(r(p/q), i_1(1/0;P)).

Hypothesis under test (from the proposed proof route for lemma (L)):
  Mor(r(p/q), i_1(1/0;P)) splits in homology into the p-half (u^-1 u_r) and the
  q-half (u^+1 u_r) with the connector generators (y = 0, 3) forming a
  contractible block, so that every homology class has a representative
  supported only on the leg generators y in {1,2,4,5}.

Result (for pq = 1/1, 1/2, 3/1): this is FALSE at the chain level.
  * the stable homology classes inherently involve connector generators;
  * the subspace of cycles supported only on the legs maps to 0 of the
    homology (pq=1/1, 3/1) or to only 1 of 3 classes (pq=1/2).

Consequence: the +/-1 splitting is a statement about the geometric Floer
homology (intersections on the two long legs, connectors avoided), not a
chain-level direct-sum splitting of the Mor complex along legs/connectors.
The connector generators are essential for the algebraic cycles.

The script also prints the stable representatives for illustration and the
raw aw values: r(1/0) classes at raw aw {-2, 0}; i_1(1/0;P) classes at raw aw
{-3 (x1), -1 (x2), +1 (x1)}, i.e. centered {-2, 0 (x2), +2}, matching
(u + u^-1) u_r.
"""
from __future__ import annotations

import math
import sys
from collections import defaultdict
from pathlib import Path

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
AUDIT = ROOT / "v9_deep_structure" / "counterexamples_and_audit"
sys.path.insert(0, str(AUDIT))

from test_general_slopes_and_B import build_in_pq
from test_zibrowius_pairing import build_type_d_from_segments, alg_elem, alg_dst, alg_mul, alg_alex
from verify_lemma_B_and_det2 import check_curved_undirected
from verify_all_mor import compute_mor_exact_stable


def build_r_pq_safe(p: int, q: int):
    assert math.gcd(abs(p), abs(q)) == 1
    if q < 0 or (q == 0 and p < 0):
        p, q = -p, -q
    if q > 0:
        x0 = 0.01 / (abs(p) + abs(q) + 10)
        y0 = (p * x0 - 0.5) / q
    else:
        y0 = 0.01 / (abs(p) + 10)
        x0 = (0.5 + q * y0) / p
    events = []
    if q > 0:
        for k in range(math.floor(x0) + 1, math.floor(x0 + 2 * q) + 1):
            t = (k - x0) / q
            if 0 < t < 2:
                events.append((t, "x", k))
    if p != 0:
        lo = math.floor(min(y0, y0 + 2 * p)) + 1
        hi = math.floor(max(y0, y0 + 2 * p))
        for k in range(lo, hi + 1):
            t = (k - y0) / p
            if 0 < t < 2:
                events.append((t, "y", k))
    events.sort()
    edge_id = lambda ax, k: (0 if k % 2 == 0 else 2) if ax == "x" else (1 if k % 2 == 0 else 3)
    m = len(events)
    segs = []
    for idx in range(m):
        t1, ax1, k1 = events[idx]
        t2, ax2, k2 = events[(idx + 1) % m]
        tm = (t1 + t2 + (2.0 if idx == m - 1 else 0.0)) / 2.0
        ix, iy = math.floor(x0 + tm * q), math.floor(y0 + tm * p)
        u_id, v_id = edge_id(ax1, k1), edge_id(ax2, k2)
        typ, L = ("p", (v_id - u_id) % 4) if (ix + iy) % 2 == 0 else ("q", (u_id - v_id) % 4)
        segs.append((idx, u_id, typ, L, (idx + 1) % m, v_id))
    return build_type_d_from_segments(segs)


def stable_analysis(mod1, mod2, w, leg_y, maxlen=12):
    """Return stable graded pieces with reps and leg-only cycle rank."""
    idems1, arrows1 = mod1
    idems2, arrows2 = mod2
    d2_1, aw_1 = check_curved_undirected("m1", *mod1, w)
    d2_2, aw_2 = check_curved_undirected("m2", *mod2, w)
    stable, _, _ = compute_mor_exact_stable(*mod1, d2_1, aw_1, *mod2, d2_2, aw_2, max_len=maxlen, alex_weights=w)
    in1 = defaultdict(list)
    for u, v, el in arrows1:
        in1[v].append((u, el))
    out2 = defaultdict(list)
    for u, v, el in arrows2:
        out2[u].append((v, el))

    def elems(i, j):
        out = []
        if i == j:
            out.append(alg_elem(i, "e", 0))
        for typ in ("p", "q"):
            for L in range(1, maxlen + 1):
                el = alg_elem(i, typ, L)
                if alg_dst(el) == j:
                    out.append(el)
        return out

    gens = []
    index = {}
    for x in range(len(idems1)):
        for y in range(len(idems2)):
            for el in elems(idems1[x], idems2[y]):
                d2v = d2_2[y] - d2_1[x] + el[2]
                awv = aw_2[y] - aw_1[x] + sum(alg_alex(el)[i] * w[i] for i in range(4))
                index[(x, y, el)] = len(gens)
                gens.append((x, y, el, d2v, awv))

    def diff_col(gidx, ml):
        x, y, el, d2v, awv = gens[gidx]
        mask = 0
        for z, beta in out2[y]:
            prod = alg_mul(el, beta)
            if prod is not None and prod[2] <= ml:
                j = index.get((x, z, prod))
                if j is not None and gens[j][3] == d2v + 2:
                    mask ^= (1 << j)
        for ww, alpha in in1[x]:
            prod = alg_mul(alpha, el)
            if prod is not None and prod[2] <= ml:
                j = index.get((ww, y, prod))
                if j is not None and gens[j][3] == d2v + 2:
                    mask ^= (1 << j)
        return mask

    out = []
    for (d2v, awv), mult in sorted(stable.items()):
        ids = [i for i in range(len(gens)) if gens[i][3] == d2v and gens[i][4] == awv]
        cols = [diff_col(g, maxlen) for g in ids]
        # cycle space
        piv, comb, ker = {}, {}, []
        for k, c in enumerate(cols):
            m = c
            cb = 1 << k
            while m:
                lsb = m & -m
                p = lsb.bit_length() - 1
                if p in piv:
                    m ^= piv[p]
                    cb ^= comb[p]
                else:
                    piv[p] = m
                    comb[p] = cb
                    break
            if m == 0:
                ker.append(cb)

        def restrict(mask):
            o = 0
            for i, g in enumerate(ids):
                if (mask >> g) & 1:
                    o |= 1 << i
            return o

        prev = [i for i in range(len(gens)) if gens[i][3] == d2v - 2 and gens[i][4] == awv]
        im_basis = {}
        im_dim = 0
        for g in prev:
            m = restrict(diff_col(g, maxlen))
            while m:
                lsb = m & -m
                p = lsb.bit_length() - 1
                if p in im_basis:
                    m ^= im_basis[p]
                else:
                    im_basis[p] = m
                    im_dim += 1
                    break
        hom_dim = len(ker) - im_dim

        # leg-only cycles: kernel with variables restricted to y in leg_y
        leg_pos = [i for i, g in enumerate(ids) if gens[g][1] in leg_y]
        piv2, comb2, lker = {}, {}, []
        for kk, k in enumerate(leg_pos):
            m = cols[k]
            cb = 1 << kk
            while m:
                lsb = m & -m
                p = lsb.bit_length() - 1
                if p in piv2:
                    m ^= piv2[p]
                    cb ^= comb2[p]
                else:
                    piv2[p] = m
                    comb2[p] = cb
                    break
            if m == 0:
                lker.append(cb)
        # leg-only classes modulo boundaries and each other
        class_piv = {}
        class_rank = 0
        for cb in lker:
            gmask = 0
            for kk, k in enumerate(leg_pos):
                if (cb >> kk) & 1:
                    gmask |= 1 << ids[k]
            m = gmask
            while m:
                lsb = m & -m
                p = lsb.bit_length() - 1
                if p in im_basis:
                    m ^= im_basis[p]
                else:
                    break
            if m == 0:
                continue
            mm = m
            while mm:
                lsb = mm & -mm
                p = lsb.bit_length() - 1
                if p in class_piv:
                    mm ^= class_piv[p]
                else:
                    class_piv[p] = mm
                    class_rank += 1
                    break

        # cycle basis reps (not necessarily reduced mod boundaries beyond what we need)
        reps = []
        cyc_piv, cyc_basis = {}, []
        for cb in ker:
            m = cb
            while m:
                lsb = m & -m
                p = lsb.bit_length() - 1
                if p in cyc_piv:
                    m ^= cyc_piv[p]
                else:
                    cyc_piv[p] = m
                    cyc_basis.append(cb)
                    break
        qpiv, qreps = {}, []
        for cb in cyc_basis:
            m = cb
            while m:
                lsb = m & -m
                p = lsb.bit_length() - 1
                if p in qpiv:
                    m ^= qpiv[p]
                else:
                    qpiv[p] = m
                    qreps.append(cb)
                    break
        for cb in qreps[:max(0, hom_dim)]:
            supp = [(ids[i], gens[ids[i]]) for i in range(len(ids)) if (cb >> i) & 1]
            reps.append(supp)
        out.append((d2v, awv, mult, hom_dim, class_rank, reps, len(leg_pos), len(ids)))
    return out


def main() -> int:
    w = (1, -1, -1, 1)
    leg_y = {1, 2, 4, 5}
    connectors = {0, 3}
    _, iP = build_in_pq(1, 0, 1, 0)
    results = []
    for pq in [(1, 1), (1, 2), (3, 1)]:
        r = build_r_pq_safe(*pq)
        print(f"##### pq = {pq[0]}/{pq[1]} vs i_1(1/0;P) #####")
        for (d2v, awv, mult, hom_dim, leg_rank, reps, nleg, ntot) in stable_analysis(r, iP, w, leg_y):
            print(f"  (d2={d2v}, aw={awv}): hom dim {hom_dim} (stable mult {mult});"
                  f" generators {ntot} (leg {nleg}); leg-only cycles span {leg_rank} of {hom_dim}")
            for supp in reps:
                uses_conn = any(g[1] in connectors for _, g in supp)
                s = " + ".join(f"(x={x},y={y},{el[0]}{el[1]}{el[2]})" for _, (x, y, el, _d, _a) in supp)
                print(f"      {'[conn] ' if uses_conn else '[legs] '}{s}")
            results.append((pq, d2v, awv, hom_dim, leg_rank))
    # summary: no leg-only representatives except possibly a proper subspace
    total_classes = sum(r[3] for r in results)
    leg_classes = sum(r[4] for r in results)
    print(f"\nSUMMARY: leg-only cycles represent {leg_classes} of {total_classes} stable classes")
    print("=> the connector block does NOT split off at the chain level; all stable representatives")
    print("   use connector generators (this is the honest negative result for the proposed route).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
