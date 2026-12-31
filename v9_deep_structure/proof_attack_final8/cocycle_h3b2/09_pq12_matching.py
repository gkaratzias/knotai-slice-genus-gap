"""Second worked example for (L): pq = 1/2, resolution-level half membership.

For pq = 1/2, s = 1/0, w_H, both pairs P and Q, this script prints the stable
resolutions of
    (r(1/2), r(1/0))  ->  u_r classes   (raw aw a)
    (r(1/2), M_P/M_Q) ->  u_i classes   (raw aw a-1, a, a+1)
and, in every u_i block, classifies each canonical homology basis vector as

    A-only   : lies in H_A (has a cycle representative supported on
               {connectors 0,3} U {leg A, aw = -1})
    B-only   : lies in H_B (representative on {connectors 0,3} U {leg B, aw = +1})
    A & B    : lies in H_A ∩ H_B  (the overlap found by 06/07/08)
    mixed    : lies in neither (the codimension)

Expected (from 06/07/08): dim H_A(aw) = u_r(aw+1), dim H_B(aw) = u_r(aw-1),
dim H(aw) = sum, and dim H_A + dim H_B = dim H; but H is not the direct sum:
at pq = 1/2 there is overlap 1 and codim 1 at raw aw = -3 and aw = -1.

This is a worked example (pq = 1/2), not the general-p/q proof.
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

ALLOW_A = {0, 1, 2, 3}
ALLOW_B = {0, 3, 4, 5}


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


def block_data(mod1, mod2, w, maxlen=12):
    """Return list of blocks: (d2, aw, Hdim, basis vectors, support strings,
    half-membership labels, dims of H_A, H_B, H_A+H_B, overlap, codim)."""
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
                    mask ^= 1 << j
        for ww, alpha in in1[x]:
            prod = alg_mul(alpha, el)
            if prod is not None and prod[2] <= ml:
                j = index.get((ww, y, prod))
                if j is not None and gens[j][3] == d2v + 2:
                    mask ^= 1 << j
        return mask

    def gauss_basis(vecs):
        piv = {}
        basis = []
        for v in vecs:
            m = v
            while m:
                lsb = m & -m
                p = lsb.bit_length() - 1
                if p in piv:
                    m ^= piv[p]
                else:
                    piv[p] = m
                    basis.append(v)
                    break
        return basis

    def reduce_mod(m, piv):
        while m:
            lsb = m & -m
            p = lsb.bit_length() - 1
            if p in piv:
                m ^= piv[p]
            else:
                break
        return m

    out = []
    for (d2v, awv), mult in sorted(stable.items()):
        ids = [i for i in range(len(gens)) if gens[i][3] == d2v and gens[i][4] == awv]
        cols = [diff_col(g, maxlen) for g in ids]

        def restrict(mask):
            o = 0
            for i, g in enumerate(ids):
                if (mask >> g) & 1:
                    o |= 1 << i
            return o

        def ker_of(subset):
            piv, comb, ker = {}, {}, []
            for kk, k in enumerate(subset):
                m = cols[k]
                cb = 1 << kk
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
            return ker

        prev = [i for i in range(len(gens)) if gens[i][3] == d2v - 2 and gens[i][4] == awv]
        im_vecs = [restrict(diff_col(g, maxlen)) for g in prev]
        im_piv = {}
        for v in im_vecs:
            m = v
            while m:
                lsb = m & -m
                p = lsb.bit_length() - 1
                if p in im_piv:
                    m ^= im_piv[p]
                else:
                    im_piv[p] = m
                    break
        im_dim = len(im_piv)

        ker = ker_of(list(range(len(ids))))
        # canonical H basis: reduce kernel mod boundaries, then Gaussian
        h_vecs = [reduce_mod(cb, im_piv) for cb in ker]
        h_basis = gauss_basis(h_vecs)
        Hdim = len(h_basis)

        def subspace_basis(allow):
            subset = [i for i, g in enumerate(ids) if gens[g][1] in allow]
            lk = ker_of(subset)
            vecs = []
            for cb in lk:
                gmask = 0
                for kk, k in enumerate(subset):
                    if (cb >> kk) & 1:
                        gmask |= 1 << k
                vecs.append(reduce_mod(gmask, im_piv))
            return gauss_basis(vecs)

        bA = subspace_basis(ALLOW_A)
        bB = subspace_basis(ALLOW_B)
        pivA = {}
        for v in bA:
            m = v
            while m:
                lsb = m & -m
                p = lsb.bit_length() - 1
                if p in pivA:
                    m ^= pivA[p]
                else:
                    pivA[p] = m
                    break
        pivB = {}
        for v in bB:
            m = v
            while m:
                lsb = m & -m
                p = lsb.bit_length() - 1
                if p in pivB:
                    m ^= pivB[p]
                else:
                    pivB[p] = m
                    break
        # union basis
        upiv = dict(pivA)
        for v in bB:
            m = v
            while m:
                lsb = m & -m
                p = lsb.bit_length() - 1
                if p in upiv:
                    m ^= upiv[p]
                else:
                    upiv[p] = m
                    break
        ABdim = len(upiv)

        def in_span(v, piv):
            m = v
            while m:
                lsb = m & -m
                p = lsb.bit_length() - 1
                if p in piv:
                    m ^= piv[p]
                else:
                    break
            return m == 0

        classes = []
        for v in h_basis:
            inA = in_span(v, pivA)
            inB = in_span(v, pivB)
            label = "A&B" if (inA and inB) else ("A-only" if inA else ("B-only" if inB else "mixed"))
            supp = []
            for i in range(len(ids)):
                if (v >> i) & 1:
                    g = ids[i]
                    x, y, el = gens[g][0], gens[g][1], gens[g][2]
                    supp.append((x, y, f"{el[0]}{el[1]}{el[2]}"))
            classes.append((label, supp))
        out.append(dict(d2=d2v, aw=awv, H=Hdim, A=len(bA), B=len(bB),
                        AB=ABdim, ov=len(bA) + len(bB) - ABdim, cod=Hdim - ABdim,
                        classes=classes))
    return out


def fmt(supp):
    return " + ".join(f"(x={x},y={y},{el})" for x, y, el in supp)


def main() -> int:
    w = (1, -1, -1, 1)
    R0 = build_r_pq_safe(1, 0)
    _, MP = build_in_pq(1, 0, 1, 0)
    _, MQ = build_in_pq(1, 0, 1, 1)
    r = build_r_pq_safe(1, 2)

    ur_blocks = block_data(r, R0, w)
    print("### u_r = HF(r(1/2), r(1/0))")
    for b in ur_blocks:
        print(f"raw aw {b['aw']:>3} (d2={b['d2']}), dim {b['H']}")
        for lab, supp in b["classes"]:
            print(f"    {fmt(supp)}")

    for pname, M in [("P", MP), ("Q", MQ)]:
        print(f"\n### u_i = HF(r(1/2), M_{pname})")
        ui_blocks = block_data(r, M, w)
        for b in ui_blocks:
            print(f"raw aw {b['aw']:>3} (d2={b['d2']}): H={b['H']}, A={b['A']}, B={b['B']}, "
                  f"A+B={b['AB']}, overlap={b['ov']}, codim={b['cod']}")
            for lab, supp in b["classes"]:
                print(f"    [{lab:6s}] {fmt(supp)}")
        # expected dims
        ur = {b["aw"]: b["H"] for b in ur_blocks}
        for b in ui_blocks:
            aw = b["aw"]
            assert b["H"] == ur.get(aw + 1, 0) + ur.get(aw - 1, 0), b
            assert b["A"] == ur.get(aw + 1, 0), b
            assert b["B"] == ur.get(aw - 1, 0), b
        print(f"dimension checks for pair {pname}: OK")

    print("\nSecond worked example (pq = 1/2) printed; overlapping/mixed classes identified.")
    print("EXIT = 0")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
