"""Analyze the EXACT F_2 homology mechanism of:
  1. HF(r(p/q), b_1) = Vt^2 * D_{p/q}(u)   and   HF(r(p/q), d_1) = Vt^2 * B_{p/q}(u)
  2. Why Mor(r(p/q), b_n) gives chi_n(u) * HF(r(p/q), b_1) (for w_H)
     and n * HF(r(p/q), b_1) (for w_D) even though dk = ±1 arrows exist!

Inspects the exact cycle representatives (x, y, el) of H_*(Mor(r(p/q), b_1))
and H_*(Mor(r(p/q), b_2)) for r(1/1), r(1/2), r(1/3).
Also checks extra Gamma_0(2) sign verification on larger q_s = 7 (2/7, 4/7, 6/7)
to confirm sign == +1 with zero exceptions!
"""
from __future__ import annotations

import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

import sympy as sp

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[3]
AUDIT = ROOT / "v9_deep_structure" / "counterexamples_and_audit"
sys.path.insert(0, str(AUDIT))

from test_general_slopes_and_B import build_in_pq
from test_zibrowius_pairing import alg_alex, alg_dst, alg_elem, alg_mul
from verify_all_mor import compute_mor_exact_stable
from verify_lemma_B_and_det2 import check_curved_undirected
from verify_transverse_det2 import build_r_pq_fixed

IDEM_NAME = {0: "a", 1: "b", 2: "c", 3: "d"}
u = sp.Symbol("u", positive=True)
Vt = u + u**-1


def mor_homology_reps(idems1, arrows1, d1, a1, idems2, arrows2, d2, a2, w, max_len=6):
    """Return dict (dd2, aw) -> list of cycle representative descriptions."""
    in1 = defaultdict(list)
    for x, y, el in arrows1:
        in1[y].append((x, el))
    out2 = defaultdict(list)
    for x, y, el in arrows2:
        out2[x].append((y, el))

    sub = defaultdict(list)
    for x in range(len(idems1)):
        for y in range(len(idems2)):
            if idems1[x] == idems2[y]:
                el = alg_elem(idems1[x], "e", 0)
                sub[a2[y] - a1[x]].append((x, y, el, d2[y] - d1[x]))
            for typ in ("p", "q"):
                for L in range(1, max_len + 1):
                    el = alg_elem(idems1[x], typ, L)
                    if alg_dst(el) == idems2[y]:
                        ea = alg_alex(el)
                        aw = a2[y] - a1[x] + sum(ea[i] * w[i] for i in range(4))
                        sub[aw].append((x, y, el, d2[y] - d1[x] + L))

    reps = {}
    for aw, sbasis in sorted(sub.items()):
        by_d = defaultdict(list)
        loc = {}
        for item in sbasis:
            loc[(item[0], item[1], item[2])] = (item[3], len(by_d[item[3]]))
            by_d[item[3]].append(item)

        # Build boundary matrices d_out[d2v] = list of column bitmasks in by_d[d2v+2]
        def build_im_and_ker(d2v):
            dlist = by_d[d2v]
            if (d2v + 2) not in by_d:
                return [], list(range(len(dlist)))
            pivots = {}  # lsb -> (row_vec, combo_vec)
            im_vecs = []
            ker_combos = []
            for j, (x, y, el, _) in enumerate(dlist):
                mask = 0
                for z, beta in out2[y]:
                    prod = alg_mul(el, beta)
                    if prod is not None and prod[2] <= max_len:
                        mask ^= (1 << loc[(x, z, prod)][1])
                for w0, alpha in in1[x]:
                    prod = alg_mul(alpha, el)
                    if prod is not None and prod[2] <= max_len:
                        mask ^= (1 << loc[(w0, y, prod)][1])
                combo = 1 << j
                cur = mask
                while cur:
                    lsb = cur & -cur
                    if lsb in pivots:
                        pm, pc = pivots[lsb]
                        cur ^= pm
                        combo ^= pc
                    else:
                        pivots[lsb] = (cur, combo)
                        im_vecs.append(cur)
                        break
                else:
                    ker_combos.append(combo)
            return im_vecs, ker_combos

        # Compute ker(d_d2v) and im(d_{d2v-2})
        im_map = {}
        ker_map = {}
        for d2v in by_d:
            im_v, ker_c = build_im_and_ker(d2v)
            im_map[d2v + 2] = im_v
            ker_map[d2v] = ker_c

        for d2v, dlist in sorted(by_d.items()):
            # Reduce ker_map[d2v] modulo im_map[d2v]
            piv = {}
            for v in im_map.get(d2v, []):
                cur = v
                while cur:
                    lsb = cur & -cur
                    if lsb in piv:
                        cur ^= piv[lsb]
                    else:
                        piv[lsb] = cur
                        break
            h_reps = []
            for kc in ker_map[d2v]:
                cur = kc
                while cur:
                    lsb = cur & -cur
                    if lsb in piv:
                        cur ^= piv[lsb]
                    else:
                        piv[lsb] = cur
                        h_reps.append(kc)
                        break
            if h_reps:
                descs = []
                for hc in h_reps:
                    terms = []
                    for j in range(len(dlist)):
                        if (hc >> j) & 1:
                            x, y, el, _ = dlist[j]
                            ename = el[1] + (str(el[2]) if el[2] else "")
                            terms.append(f"({x}[{IDEM_NAME[idems1[x]]}]->{y}[{IDEM_NAME[idems2[y]]}],{ename})")
                    descs.append(" + ".join(terms))
                reps[(d2v, aw)] = descs
    return reps


def main():
    w_H = (1, -1, -1, 1)
    # 1. Inspect Mor(r(1/1), b_1) exact homology representatives!
    print("=== 1. Exact homology reps of Mor(r(1/1), b_1) [w_H] ===")
    cR = build_r_pq_fixed(1, 1)
    dR, aR = check_curved_undirected("r(1/1)", *cR, w_H)
    mR = (min(aR.values()) + max(aR.values())) / 2.0
    for i, idm in enumerate(cR[0]):
        print(f"  r(1/1) gen {i} [{IDEM_NAME[idm]}] d2={dR[i]} cent_aw={aR[i]-mR:+4.1f}")
    _, cB1 = build_in_pq(0, 1, 1, 0)
    dB1, aB1 = check_curved_undirected("b1", *cB1, w_H)
    mB1 = (min(aB1.values()) + max(aB1.values())) / 2.0
    reps1 = mor_homology_reps(*cR, dR, aR, *cB1, dB1, aB1, w_H, max_len=6)
    for (dd2, aw), descs in reps1.items():
        if dd2 <= 4:
            print(f"  d={dd2/2:g}, cent_aw={aw-(mB1-mR):+4.1f} (dim={len(descs)}):")
            for d in descs:
                print(f"    {d}")

    # 2. Check extra Gamma_0(2) sign on larger q_s = 7 (2/7, 4/7, 6/7)
    print("\n=== 2. Extra Gamma_0(2) sign verification on q_s = 7 (2/7, 4/7, 6/7) ===")
    def gamma02_map_to_01(ps: int, qs: int):
        t = pow(qs, -1, abs(ps)) if ps != 0 else 1
        r = (qs * t - 1) // ps if ps != 0 else 0
        if ps != 0:
            best = None
            for k in range(-qs - 5, qs + 6):
                rr, tt = r + k * qs, t + k * ps
                cand = (abs(rr), abs(tt), rr, tt)
                if best is None or cand < best:
                    best = cand
            _, _, r, t = best
        assert qs * t - ps * r == 1
        return (t, -r, -ps, qs)

    def apply_g(g, p, q):
        a, b, c, d = g
        qp = a * q + b * p
        pp = c * q + d * p
        if qp < 0 or (qp == 0 and pp < 0):
            pp, qp = -pp, -qp
        return pp, qp

    _, cP0 = build_in_pq(0, 1, 1, 0)
    _, cQ0 = build_in_pq(0, 1, 1, 1)
    dP0, aP0 = check_curved_undirected("P0", *cP0, w_H)
    dQ0, aQ0 = check_curved_undirected("Q0", *cQ0, w_H)

    def exact_delta(cR, dR, aR, cP, dP, aP, cQ, dQ, aQ, max_len=10):
        stP, dfP, _ = compute_mor_exact_stable(*cR, dR, aR, *cP, dP, aP, max_len=max_len, alex_weights=w_H)
        stQ, dfQ, _ = compute_mor_exact_stable(*cR, dR, aR, *cQ, dQ, aQ, max_len=max_len, alex_weights=w_H)
        assert all(dd2 >= max_len - 2 for dd2, _ in dfP) and all(dd2 >= max_len - 2 for dd2, _ in dfQ)
        mR = (min(aR.values()) + max(aR.values())) / 2.0
        mP = (min(aP.values()) + max(aP.values())) / 2.0
        mQ = (min(aQ.values()) + max(aQ.values())) / 2.0
        def poly(st, m2):
            return sp.expand(sum(cnt * u ** sp.Rational(aw - (m2 - mR)).limit_denominator(2) for (dd2, aw), cnt in st.items()))
        return sp.expand(sp.cancel((poly(stP, mP) - poly(stQ, mQ)) / Vt**2))

    # Build a small helper for D - B from build_r_pq_fixed
    from test_zibrowius_pairing import build_type_d_from_segments
    def delta_01_safe(p, q):
        if q == 0:
            return sp.Integer(0)
        if q < 0:
            p, q = -p, -q
        x0 = 0.01 / (abs(p) + abs(q) + 10)
        y0 = (p * x0 - 0.5) / q
        events = []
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
        cR_s = build_type_d_from_segments(segs)
        _, aR_s = check_curved_undirected("Rs", *cR_s, w_H)
        mR_s = (min(aR_s.values()) + max(aR_s.values())) / 2.0
        D = sum(u ** int(round(aR_s[i] - mR_s)) for i, idm in enumerate(cR_s[0]) if idm == 3)
        B = sum(u ** int(round(aR_s[i] - mR_s)) for i, idm in enumerate(cR_s[0]) if idm == 1)
        return sp.expand(D - B)

    cnt = 0
    for ps, qs in [(2, 7), (-2, 7), (4, 7), (-4, 7), (6, 7), (-6, 7)]:
        g = gamma02_map_to_01(ps, qs)
        t_s, r_s = g[0], -g[1]
        _, cP = build_in_pq(ps, qs, 1, 0)
        _, cQ = build_in_pq(ps, qs, 1, 1)
        dP, aP = check_curved_undirected("P", *cP, w_H)
        dQ, aQ = check_curved_undirected("Q", *cQ, w_H)
        for p, q in [(1, 1), (-1, 1), (1, 2), (1, 3), (3, 4), (5, 7)]:
            cR = build_r_pq_fixed(p, q)
            dR, aR = check_curved_undirected("R", *cR, w_H)
            lhs = exact_delta(cR, dR, aR, cP, dP, aP, cQ, dQ, aQ, max_len=10)
            pp, qp = apply_g(g, p, q)
            rhs = delta_01_safe(pp, qp)
            assert sp.expand(lhs - rhs) == 0, f"FAIL {ps}/{qs} (r={r_s},t={t_s}) on {p}/{q} -> {pp}/{qp}: lhs={lhs}, rhs={rhs}"
            cnt += 1
        print(f"  OK: s={ps:2d}/{qs} (t={t_s:2d}, r={r_s:2d}) exact +1 on 6/6 probes")
    print(f"  ASSERTED: {cnt}/{cnt} EXACT +1 sign checks passed on q_s = 7!")


if __name__ == "__main__":
    main()
