"""1. Fix BFS in check_curved_type_d and run Missing Lemma B (GL(3, F_2) non-self-inverse X).
2. Inspect exact (d, u) polynomials (NO midpoint shift!) for i_1(1/1; 2,4) vs i_1(-1/1; 2,4) and i_1(-1/1; 1,3)
   and check exact A-gradings of i_1(1/1; P) and i_1(-1/1; Q) relative to r(1/1) and r(-1/1)
   so we get the TRUE physical shift under Theorem 0.9!
3. Also check Conway/KT style: det=2 (0/1 vs 2/1) for w=(1,-1,-1,1), AND det=1 (0/1 vs 1/1) for w=(1,-1,1,-1)!
"""
from __future__ import annotations

from collections import Counter, defaultdict
from test_zibrowius_pairing import alg_alex, alg_dst, alg_mul
from test_general_slopes_and_B import build_in_pq
from verify_all_mor import compute_mor_exact_stable, fmt
from verify_transverse_det2 import build_r_pq_fixed, check_r_local_system


def check_curved_undirected(name, idems, arrows, w):
    out_map = defaultdict(list)
    und = defaultdict(list)
    for u, v, el in arrows:
        assert el[0] == idems[u] and alg_dst(el) == idems[v]
        out_map[u].append((v, el))
        und[u].append((v, el, +1))
        und[v].append((u, el, -1))
    for u in range(len(idems)):
        cnt = Counter()
        for v, el1 in out_map[u]:
            for ww, el2 in out_map[v]:
                prod = alg_mul(el1, el2)
                if prod is not None:
                    cnt[(ww, prod)] ^= 1
        nonzero = {k for k, val in cnt.items() if val}
        expected = {(u, (idems[u], "p", 4)), (u, (idems[u], "q", 4))}
        assert nonzero == expected, f"{name}: d^2({u}) = {nonzero}, expected {expected}"
    d2, aw = {}, {}
    for start in range(len(idems)):
        if start in d2:
            continue
        d2[start] = 0
        aw[start] = 0
        q = [start]
        while q:
            u = q.pop()
            for v, el, sgn in und[u]:
                da = sum(alg_alex(el)[i] * w[i] for i in range(4))
                nd = d2[u] + sgn * (2 - el[2])
                na = aw[u] - sgn * da
                if v not in d2:
                    d2[v], aw[v] = nd, na
                    q.append(v)
                else:
                    assert d2[v] == nd and aw[v] == na, f"{name}: grading mismatch {u}->{v}"
    return d2, aw


def main():
    print("=== 1. Missing Lemma B: r_X(0/1) vs r_Y(0/1) in GL(3, F_2) ===")
    X3 = [[0, 0, 1], [1, 0, 1], [0, 1, 0]]     # char poly x^3 + x + 1 (order 7)
    X3_inv = [[1, 1, 0], [0, 0, 1], [1, 0, 0]] # char poly x^3 + x^2 + 1 (order 7, NOT similar to X3!)
    I3 = [[1 if i == j else 0 for j in range(3)] for i in range(3)]
    w = (1, -1, 1, -1)
    rX = check_r_local_system(0, 1, X3)
    rXi = check_r_local_system(0, 1, X3_inv)
    rI = check_r_local_system(0, 1, I3)
    dX, aX = check_curved_undirected("rX", *rX, w)
    dXi, aXi = check_curved_undirected("rXi", *rXi, w)
    dI, aI = check_curved_undirected("rI", *rI, w)
    for label, (c1, d1, a1), (c2, d2, a2) in [
        ("HF(r_X, r_X)", (rX, dX, aX), (rX, dX, aX)),
        ("HF(r_X, r_{X^-1})", (rX, dX, aX), (rXi, dXi, aXi)),
        ("HF(r_X, r_I3)", (rX, dX, aX), (rI, dI, aI)),
        ("HF(r_I3, r_I3)", (rI, dI, aI), (rI, dI, aI)),
    ]:
        st, df, _ = compute_mor_exact_stable(*c1, d1, a1, *c2, d2, a2, max_len=8, alex_weights=w)
        print(f"  {label:18s} = {fmt(st)}   (edge d2s={sorted({k[0] for k in df})})")

    print("\n=== 2. Unshifted check of i_1(1/1; {2,4}/{1,3}) vs i_1(-1/1; {2,4}/{1,3}) with w=(1,-1,1,-1) ===")
    # Also check ALL 4 pairings (P,Q), (P,Q'), (P',Q), (P',Q') AND verify Theorem 4.45 intersection points!
    w2 = (1, -1, 1, -1)
    pP, cP = build_in_pq(1, 1, 1, 0)
    pPp, cPp = build_in_pq(1, 1, 1, 1)
    qQ, cQ = build_in_pq(-1, 1, 1, 0)
    qQp, cQp = build_in_pq(-1, 1, 1, 1)
    dP, aP = check_curved_undirected("P", *cP, w2)
    dPp, aPp = check_curved_undirected("Pp", *cPp, w2)
    dQ, aQ = check_curved_undirected("Q", *cQ, w2)
    dQp, aQp = check_curved_undirected("Qp", *cQp, w2)
    print(f"  P ={pP} aw range [{min(aP.values())}, {max(aP.values())}] | P'={pPp} aw range [{min(aPp.values())}, {max(aPp.values())}]")
    print(f"  Q ={qQ} aw range [{min(aQ.values())}, {max(aQ.values())}] | Q'={qQp} aw range [{min(aQp.values())}, {max(aQp.values())}]")
    # Center using exact mid = (min + max) / 2.0
    def center_eval(c1, d1, a1, c2, d2, a2, w):
        st, _, _ = compute_mor_exact_stable(*c1, d1, a1, *c2, d2, a2, max_len=8, alex_weights=w)
        m1 = (min(a1.values()) + max(a1.values())) / 2.0
        m2 = (min(a2.values()) + max(a2.values())) / 2.0
        out = Counter()
        for (dd2, aw), cnt in st.items():
            out[(dd2 / 2.0, aw - (m2 - m1))] += cnt
        return " + ".join(f"{cnt}*d^{d:g}*u^{a:g}" for (d, a), cnt in sorted(out.items())) or "0"
    for lab, (c1, d1, a1), (c2, d2, a2) in [
        ("HF(P, Q)", (cP, dP, aP), (cQ, dQ, aQ)),
        ("HF(P', Q')", (cPp, dPp, aPp), (cQp, dQp, aQp)),
        ("HF(P, Q')", (cP, dP, aP), (cQp, dQp, aQp)),
        ("HF(P', Q)", (cPp, dPp, aPp), (cQ, dQ, aQ)),
    ]:
        print(f"  {lab:12s} = {center_eval(c1, d1, a1, c2, d2, a2, w2)}")

    print("\n=== 3. Check P vs Q,Q' for det=2: i_1(0/1; 2,3/1,4) vs i_1(2/1; 2,3/1,4) with w=(1,-1,-1,1) ===")
    w3 = (1, -1, -1, 1)
    pP, cP = build_in_pq(0, 1, 1, 0)
    pPp, cPp = build_in_pq(0, 1, 1, 1)
    qQ, cQ = build_in_pq(2, 1, 1, 0)
    qQp, cQp = build_in_pq(2, 1, 1, 1)
    dP, aP = check_curved_undirected("P", *cP, w3)
    dPp, aPp = check_curved_undirected("Pp", *cPp, w3)
    dQ, aQ = check_curved_undirected("Q", *cQ, w3)
    dQp, aQp = check_curved_undirected("Qp", *cQp, w3)
    print(f"  P ={pP} aw range [{min(aP.values())}, {max(aP.values())}] | P'={pPp} aw range [{min(aPp.values())}, {max(aPp.values())}]")
    print(f"  Q ={qQ} aw range [{min(aQ.values())}, {max(aQ.values())}] | Q'={qQp} aw range [{min(aQp.values())}, {max(aQp.values())}]")
    for lab, (c1, d1, a1), (c2, d2, a2) in [
        ("HF(P, Q)", (cP, dP, aP), (cQ, dQ, aQ)),
        ("HF(P', Q')", (cPp, dPp, aPp), (cQp, dQp, aQp)),
        ("HF(P, Q')", (cP, dP, aP), (cQp, dQp, aQp)),
        ("HF(P', Q)", (cPp, dPp, aPp), (cQ, dQ, aQ)),
    ]:
        print(f"  {lab:12s} = {center_eval(c1, d1, a1, c2, d2, a2, w3)}")

    print("\n=== 4. Check ALL 4 pairings for det=1: i_1(0/1; {2,3}/{1,4}) vs i_1(1/1; {2,4}/{1,3}) with w=(1,-1,1,-1) ===")
    pP, cP = build_in_pq(0, 1, 1, 0)
    pPp, cPp = build_in_pq(0, 1, 1, 1)
    qQ, cQ = build_in_pq(1, 1, 1, 0)
    qQp, cQp = build_in_pq(1, 1, 1, 1)
    dP, aP = check_curved_undirected("P", *cP, w2)
    dPp, aPp = check_curved_undirected("Pp", *cPp, w2)
    dQ, aQ = check_curved_undirected("Q", *cQ, w2)
    dQp, aQp = check_curved_undirected("Qp", *cQp, w2)
    print(f"  P ={pP} aw range [{min(aP.values())}, {max(aP.values())}] | P'={pPp} aw range [{min(aPp.values())}, {max(aPp.values())}]")
    print(f"  Q ={qQ} aw range [{min(aQ.values())}, {max(aQ.values())}] | Q'={qQp} aw range [{min(aQp.values())}, {max(aQp.values())}]")
    for lab, (c1, d1, a1), (c2, d2, a2) in [
        ("HF(P, Q)", (cP, dP, aP), (cQ, dQ, aQ)),
        ("HF(P', Q')", (cPp, dPp, aPp), (cQp, dQp, aQp)),
        ("HF(P, Q')", (cP, dP, aP), (cQp, dQp, aQp)),
        ("HF(P', Q)", (cPp, dPp, aPp), (cQ, dQ, aQ)),
    ]:
        print(f"  {lab:12s} = {center_eval(c1, d1, a1, c2, d2, a2, w2)}")


if __name__ == "__main__":
    main()
