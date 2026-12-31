"""Half-complex graded dimensions at s = 1/0 (CORRECTED version).

For the type D module M_P of i_1(1/0;P) (gens: connectors 0,3; leg A 1,2 with
aw=-1; leg B 4,5 with aw=+1), let

  H_A = span of homology classes having a cycle representative supported on
        y in {0,1,2,3} = {connectors 0,3} U {leg A (aw=-1)},
  H_B = span of homology classes having a cycle representative supported on
        y in {0,3,4,5} = {connectors 0,3} U {leg B (aw=+1)}.

Verified for 7 probes (1/1, 1/2, 3/1, 1/3, 3/2, 5/2, 1/4) and both pairs P,Q:

  * graded dimensions:  dim H_A(aw) = u_r(aw + 1),  dim H_B(aw) = u_r(aw - 1)
    (so H_A has the graded shape of u^{-1} u_r and H_B of u^{+1} u_r);
  * the total dimension:  H(aw) = u_r(aw+1) + u_r(aw-1) = (u+u^{-1})u_r.

IMPORTANT CORRECTION.  An earlier version of this script (commit 2b36080)
claimed the stronger statement H = H_A (+) H_B (direct sum).  That was an
artifact of a coordinate-mapping bug: cycles were mapped to global generator
indices instead of `ids` positions.  After the fix:

    dim(H_A + H_B) = H(aw)  only in 312/444 aw-blocks (30 probes x 2 pairs);
    in 116 blocks overlap=1 and codim=1; in 16 blocks overlap=2 and codim=2.

So the two shifted copies of u_r exist as graded subspaces of the right
dimensions, but they are NOT independent direct summands: they overlap and
their sum is not all of H.  The direct-sum splitting is retracted; the
geometric cover argument (`05`, REPORT 5.5) remains the right route.

Scope: s = 1/0, v_{p/q} != v_w (p odd), w_H, q > 0.
"""
from __future__ import annotations

import math
import sys
from collections import Counter, defaultdict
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

ALLOW_A = {0, 1, 2, 3}   # connectors + leg A (aw -1)
ALLOW_B = {0, 3, 4, 5}   # connectors + leg B (aw +1)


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


def aw_counts(mod1, mod2, w, maxlen=12):
    d1, a1 = check_curved_undirected("m1", *mod1, w)
    d2, a2 = check_curved_undirected("m2", *mod2, w)
    st, _, _ = compute_mor_exact_stable(*mod1, d1, a1, *mod2, d2, a2, max_len=maxlen, alex_weights=w)
    cnt = Counter()
    for (dd, awv), mult in st.items():
        cnt[awv] += int(mult)
    return cnt


def half_spans(mod1, mod2, w, maxlen=12):
    """For each stable raw aw: (H, A, B, A+B) dimensions of the half-space images."""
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

    def diff_col(gidx):
        x, y, el, d2v, awv = gens[gidx]
        mask = 0
        for z, beta in out2[y]:
            prod = alg_mul(el, beta)
            if prod is not None and prod[2] <= maxlen:
                j = index.get((x, z, prod))
                if j is not None and gens[j][3] == d2v + 2:
                    mask ^= (1 << j)
        for ww, alpha in in1[x]:
            prod = alg_mul(alpha, el)
            if prod is not None and prod[2] <= maxlen:
                j = index.get((ww, y, prod))
                if j is not None and gens[j][3] == d2v + 2:
                    mask ^= (1 << j)
        return mask

    out = {}
    for (d2v, awv), mult in sorted(stable.items()):
        ids = [i for i in range(len(gens)) if gens[i][3] == d2v and gens[i][4] == awv]
        cols = [diff_col(g) for g in ids]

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
        im_basis = {}
        im_dim = 0
        for g in prev:
            m = restrict(diff_col(g))
            while m:
                lsb = m & -m
                p = lsb.bit_length() - 1
                if p in im_basis:
                    m ^= im_basis[p]
                else:
                    im_basis[p] = m
                    im_dim += 1
                    break
        allker = ker_of(list(range(len(ids))))
        H = len(allker) - im_dim

        def span_dim(subset):
            lk = ker_of(subset)
            cpiv = {}
            rank = 0
            for cb in lk:
                gmask = 0
                for kk, k in enumerate(subset):
                    if (cb >> kk) & 1:
                        # cycle coordinates are over `ids` positions (not global indices)
                        gmask |= 1 << k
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
                    if p in cpiv:
                        mm ^= cpiv[p]
                    else:
                        cpiv[p] = mm
                        rank += 1
                        break
            return rank, cpiv

        subA = [i for i, g in enumerate(ids) if gens[g][1] in ALLOW_A]
        subB = [i for i, g in enumerate(ids) if gens[g][1] in ALLOW_B]
        rA, pivA = span_dim(subA)
        rB, pivB = span_dim(subB)
        up = dict(pivA)
        rsum = rA
        for p, m in pivB.items():
            mm = m
            while mm:
                lsb = mm & -mm
                pp = lsb.bit_length() - 1
                if pp in up:
                    mm ^= up[pp]
                else:
                    up[pp] = mm
                    rsum += 1
                    break
        # accumulate over d2 for this aw
        if awv not in out:
            out[awv] = [0, 0, 0, 0, []]
        out[awv][0] += H
        out[awv][1] += rA
        out[awv][2] += rB
        out[awv][3] += rsum
        out[awv][4].append(d2v)
    return {aw: tuple(v) for aw, v in out.items()}


def main() -> int:
    w = (1, -1, -1, 1)
    probes = [(1, 1), (1, 2), (3, 1), (1, 3), (3, 2), (5, 2), (1, 4)]
    R0 = build_r_pq_safe(1, 0)
    _, MP = build_in_pq(1, 0, 1, 0)
    _, MQ = build_in_pq(1, 0, 1, 1)

    ok = True
    tot = abH = 0
    stats = {}
    for pair_name, M in [("P", MP), ("Q", MQ)]:
        print(f"\n================ pair {pair_name} ================")
        for pq in probes:
            r = build_r_pq_safe(*pq)
            ur = aw_counts(r, R0, w)
            ui = aw_counts(r, M, w)
            hs = half_spans(r, M, w)
            aws = sorted(set(ur) | set(ui) | set(hs))
            print(f"\npq={pq[0]}/{pq[1]}: u_r[{ {int(k): v for k, v in ur.items()} }]  u_i[{ {int(k): v for k, v in ui.items()} }]")
            for aw in aws:
                H, A, B, AB, d2s = hs.get(aw, (0, 0, 0, 0, []))
                expA = ur.get(aw + 1, 0)
                expB = ur.get(aw - 1, 0)
                expH = expA + expB
                good_dims = (H == ui.get(aw, 0) == expH and A == expA and B == expB)
                if not good_dims:
                    ok = False
                tot += 1
                if AB == H:
                    abH += 1
                key = (A + B - AB, H - AB)
                stats[key] = stats.get(key, 0) + 1
                print(f"  aw={aw:>3}: H={H} (ui={ui.get(aw,0)})  A={A} (exp u^-1: {expA})"
                      f"  B={B} (exp u^+1: {expB})  A+B={AB}  overlap={A+B-AB} codim={H-AB}"
                      f"  d2={sorted(set(d2s))} {'OK' if good_dims else 'FAIL'}")
    print(f"\nblocks: {tot}; H_A(aw)=u_r(aw+1): {'all' if ok else 'FAILURES'};"
          f" A+B==H only in {abH}/{tot} blocks; (overlap,codim) distribution: {stats}")
    print("NOTE: the direct-sum claim H=H_A(+)H_B is RETRACTED; only the graded")
    print("dimensions H_A(aw)=u_r(aw+1), H_B(aw)=u_r(aw-1), H(aw)=sum, are verified.")
    print("GRADED-DIMENSION CHECKS PASS (EXIT = 0)" if ok else "FAILURES PRESENT")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
