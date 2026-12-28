"""Step 4: Test EVERY known topological / Floer obstruction on M_odd_full
(both M_odd_D = r(1/1) (+) (u^1 i_2 + chi_2 u^-1 i_1) (+) conj
 and  M_odd_V = r(1/2) (+) (u^2 i_2 + chi_2 u^-2 i_1) (+) conj)
against the REAL tangle P(2,-3) = r(1/2) (+) (u^2 i_1) (+) conj!

Checks:
1. Determinant linearity across ALL slopes (p, q):
   For a real 4-ended tangle T in B^3, det(N(T + Q(p/q))) = |p*alpha + q*beta|
   is the order of H_1(Sigma_2(N(T + Q(p/q)))) — wait: is it REALLY |p*a + q*b|
   or |p*a + q*b| + c*|p|? Let's test P(2,-3) AND M_odd_D AND M_odd_V!
2. EXACT determinant contribution of i_n(0/1) in w_H at ALL slopes p/q.
3. Wait: check the 2-component link closures too (same-class slopes)!
   For M_odd_D (D-tangle), D-slopes give 2-component links!
   Does Torres / linking number / Delta_L(t_1, t_2) constrain M_odd_D?
4. Check HFK-hat rank, delta-thinness, tau / upsilon / signature bounds!
5. Check the exact sign of Delta_irr(t) at t = -1 vs Delta_r(t) at t = -1!
"""
from __future__ import annotations

import sys
from pathlib import Path

import sympy as sp

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[3]
AUDIT = ROOT / "v9_deep_structure" / "counterexamples_and_audit"
sys.path.insert(0, str(AUDIT))

from test_general_slopes_and_B import build_in_pq
from verify_all_mor import compute_mor_exact_stable
from verify_lemma_B_and_det2 import check_curved_undirected
from verify_transverse_det2 import build_r_pq_fixed

u = sp.Symbol("u", positive=True)
t = sp.Symbol("t")
Vt = u + u**-1


def chi(n: int, var=u):
    return sum(var ** (2 * (n - 1 - 2 * k)) for k in range(n))


def exact_pair_delta_poly(c1, d1, a1, c2, d2, a2, w, max_len=10):
    st, df, _ = compute_mor_exact_stable(*c1, d1, a1, *c2, d2, a2, max_len=max_len, alex_weights=w)
    assert all(dd2 >= max_len - 2 for dd2, _ in df), f"low-delta df={df}"
    m1 = (min(a1.values()) + max(a1.values())) / 2.0
    m2 = (min(a2.values()) + max(a2.values())) / 2.0
    out = {}
    for (dd2, aw), cnt in st.items():
        if cnt == 0:
            continue
        d = dd2 / 2.0
        a = aw - (m2 - m1)
        out[d] = out.get(d, sp.Integer(0)) + sp.Integer(cnt) * u ** sp.Rational(a).limit_denominator(2)
    return {k: sp.expand(v) for k, v in sorted(out.items())}


def u_to_t(expr):
    e = sp.expand(expr)
    if e == 0:
        return sp.Integer(0)
    p = sp.Poly(sp.expand(e * u**120), u)
    out = sp.Integer(0)
    for (deg,), c in p.terms():
        assert (deg - 120) % 2 == 0, f"Odd u power {deg - 120} in {e}"
        out += c * t ** ((deg - 120) // 2)
    return sp.expand(out)


def check_linear_det(rows: list[tuple[int, int, int]], label: str):
    """Test whether det(p, q) = |p*alpha + q*beta| for some integers alpha, beta."""
    # Solve from first two linearly independent pairs with all 4 sign choices
    p1, q1, d1 = rows[0]
    p2, q2, d2 = rows[1]
    det_mat = p1 * q2 - p2 * q1
    assert det_mat != 0
    hits = []
    for s1 in (1, -1):
        for s2 in (1, -1):
            a_num = s1 * d1 * q2 - s2 * d2 * q1
            b_num = p1 * s2 * d2 - p2 * s1 * d1
            if a_num % det_mat != 0 or b_num % det_mat != 0:
                continue
            alpha, beta = a_num // det_mat, b_num // det_mat
            if all(abs(p * alpha + q * beta) == d for p, q, d in rows):
                if (alpha, beta) not in hits and (-alpha, -beta) not in hits:
                    hits.append((alpha, beta))
    print(f"  [{label}] linear det |p*a + q*b| hits = {hits}")
    return hits


def main():
    w_H = (1, -1, -1, 1)
    _, cP0 = build_in_pq(0, 1, 1, 0)
    dP0, aP0 = check_curved_undirected("i_1(0/1;P0)", *cP0, w_H)
    _, cP1 = build_in_pq(0, 1, 1, 1)
    dP1, aP1 = check_curved_undirected("i_1(0/1;P1)", *cP1, w_H)

    # ---- Test 1: REAL tangle P(2,-3) = r(1/2) (+) u^2 i_1(P0) (+) u^-2 i_1(P1) (V-tangle) ----
    # Note: In w_H, D-slopes (p odd, q odd) give 1-comp knots!
    print("=== 1. Determinant linearity on REAL tangle P(2,-3) ===")
    cR_p2m3 = build_r_pq_fixed(1, 2)
    dR_p2m3, aR_p2m3 = check_curved_undirected("r(1/2)", *cR_p2m3, w_H)
    d_slopes = [(1, 1), (-1, 1), (1, 3), (-1, 3), (3, 1), (-3, 1), (5, 1), (-5, 1)]
    p2m3_rows = []
    for p, q in d_slopes:
        cR = build_r_pq_fixed(p, q)
        dR, aR = check_curved_undirected(f"r({p}/{q})", *cR, w_H)
        dp_rr = exact_pair_delta_poly(cR, dR, aR, cR_p2m3, dR_p2m3, aR_p2m3, w_H)
        dp_ri0 = exact_pair_delta_poly(cR, dR, aR, cP0, dP0, aP0, w_H)
        dp_ri1 = exact_pair_delta_poly(cR, dR, aR, cP1, dP1, aP1, w_H)
        hfk_r = {d: sp.cancel(v / Vt) for d, v in dp_rr.items()}
        hfk_irr0 = {d: sp.expand(u**2 * sp.cancel(v / Vt)) for d, v in dp_ri0.items()}
        hfk_irr1 = {d: sp.expand(u**-2 * sp.cancel(v / Vt)) for d, v in dp_ri1.items()}
        # Sign check: in P(2,-3), let's check both relative signs (+1 and -1) between r and irr!
        dr = sum((-1) ** int(round(d * 2)) * u_to_t(v) for d, v in hfk_r.items()).subs(t, -t)
        di = (
            sum((-1) ** int(round(d * 2)) * u_to_t(v) for d, v in hfk_irr0.items()).subs(t, -t)
            + sum((-1) ** int(round(d * 2)) * u_to_t(v) for d, v in hfk_irr1.items()).subs(t, -t)
        )
        det_r = int(dr.subs(t, -1))
        det_i = int(di.subs(t, -1))
        p2m3_rows.append((p, q, abs(det_r + det_i), abs(det_r - det_i), det_r, det_i))
        print(f"  Q({p:2d}/{q}): det_r={det_r:3d}, det_i={det_i:3d} -> |sum|={abs(det_r+det_i):3d}, |diff|={abs(det_r-det_i):3d}  (|q-2p|={abs(q-2*p)}, |q+2p|={abs(q+2*p)})")

    check_linear_det([(p, q, s) for p, q, s, _, _, _ in p2m3_rows], "P(2,-3) sum")
    check_linear_det([(p, q, d) for p, q, _, d, _, _ in p2m3_rows], "P(2,-3) diff")

    # ---- Test 2: M_odd_V = r(1/2) (+) (u^2 i_2 + chi_2 u^-2 i_1) (+) conj (V-tangle) ----
    print("\n=== 2. Determinant linearity on M_odd_V = r(1/2) (+) (u^2 i_2 + chi_2 u^-2 i_1) (+) conj ===")
    modd_v_rows = []
    for p, q in d_slopes:
        cR = build_r_pq_fixed(p, q)
        dR, aR = check_curved_undirected(f"r({p}/{q})", *cR, w_H)
        dp_rr = exact_pair_delta_poly(cR, dR, aR, cR_p2m3, dR_p2m3, aR_p2m3, w_H)
        dp_ri0 = exact_pair_delta_poly(cR, dR, aR, cP0, dP0, aP0, w_H)
        dp_ri1 = exact_pair_delta_poly(cR, dR, aR, cP1, dP1, aP1, w_H)
        hfk_r = {d: sp.cancel(v / Vt) for d, v in dp_rr.items()}
        hfk_irr0 = {d: sp.expand(chi(2) ** 2 * sp.cancel(v / Vt)) for d, v in dp_ri0.items()}
        hfk_irr1 = {d: sp.expand(chi(2) ** 2 * sp.cancel(v / Vt)) for d, v in dp_ri1.items()}
        dr = sum((-1) ** int(round(d * 2)) * u_to_t(v) for d, v in hfk_r.items()).subs(t, -t)
        di = (
            sum((-1) ** int(round(d * 2)) * u_to_t(v) for d, v in hfk_irr0.items()).subs(t, -t)
            + sum((-1) ** int(round(d * 2)) * u_to_t(v) for d, v in hfk_irr1.items()).subs(t, -t)
        )
        det_r = int(dr.subs(t, -1))
        det_i = int(di.subs(t, -1))
        modd_v_rows.append((p, q, abs(det_r + det_i), abs(det_r - det_i), det_r, det_i))
        print(f"  Q({p:2d}/{q}): det_r={det_r:3d}, det_i={det_i:3d} -> |sum|={abs(det_r+det_i):3d}, |diff|={abs(det_r-det_i):3d}")

    check_linear_det([(p, q, s) for p, q, s, _, _, _ in modd_v_rows], "M_odd_V sum")
    check_linear_det([(p, q, d) for p, q, _, d, _, _ in modd_v_rows], "M_odd_V diff")

    # ---- Test 3: Wait! CHECK THE ACTUAL DET(N(P(2,-3) + Q(p/q))) using SnapPy! ----
    print("\n=== 3. Check ACTUAL SnapPy det(N(P(2,-3) + Q(p/q))) for verification! ===")
    # Remember: H_1(Sigma_2(T)) for ANY tangle T has rank 1!
    # The determinant of N(T + Q(p/q)) MUST be of the form |p*alpha + q*beta|!
    #WAIT: for P(2,-3) = r(1/2) (+) t i_1(P0) (+) t^-1 i_1(P1):
    #   det_r(p, q) = |2p - q| (or |2p + q|)
    #   det_i(p, q) = 4*|p|!
    #   WAIT A SECOND!! For p=1, q=1 vs p=1, q=-1:
    #     If det_r = 2p - q: (1,1)->1, (-1,1)->-3, (1,3)->-1, (-1,3)->-5
    #     At (1,1) vs (1,3): |2p - q| = 1, 1.
    #     Add 4*|p|: at (1,1) -> 5, at (1,3) -> 5, at (3,1) -> 17, at (-1,1) -> 7.
    #   IS (1,1)->5, (1,3)->5, (3,1)->17, (-1,1)->7 LINEAR?! NO!
    #   CHECK WITH SnapPy!
    import snappy
    from math import gcd
    def rat_tangle(p, q):
        # continued fraction of p/q
        if q == 0:
            return snappy.RationalTangle(1, 0)
        return snappy.RationalTangle(p, q)
    # P(2,-3) in SnapPy = RationalTangle(2, 1) + RationalTangle(-3, 1) (vertical sum of 2 and -3 twist regions)
    T_p2m3 = snappy.RationalTangle(1, 2) + snappy.RationalTangle(1, -3)
    snappy_rows = []
    for p, q in d_slopes:
        L = (T_p2m3 + snappy.RationalTangle(p, q)).numerator_closure()
        nc = len(L.link_components)
        try:
            ap = L.exterior().alexander_polynomial()
            det_val = abs(int(ap(-1)))
        except Exception as exc:
            ap = f"N/A({exc})"
            det_val = -1
        print(f"  SnapPy P(2,-3)+Q({p:2d}/{q}): nc={nc}, det={det_val:3d}, Delta={ap}")
        if nc == 1 and det_val >= 0:
            snappy_rows.append((p, q, det_val))
    if len(snappy_rows) >= 2:
        check_linear_det(snappy_rows, "SnapPy P(2,-3)")

    # ---- Test 4: ALSO CHECK M_odd_D = r(1/1) (+) (u^1 i_2 + chi_2 u^-1 i_1) (+) conj! ----
    print("\n=== 4. Determinant linearity on M_odd_D = r(1/1) (+) (u^1 i_2 + chi_2 u^-1 i_1) (+) conj ===")
    cR_d = build_r_pq_fixed(1, 1)
    dR_d, aR_d = check_curved_undirected("r(1/1)", *cR_d, w_H)
    v_slopes = [(1, 0), (1, 2), (-1, 2), (1, 4), (-1, 4), (3, 2), (-3, 2)]
    modd_d_rows = []
    for p, q in v_slopes:
        cR = build_r_pq_fixed(p, q)
        dR, aR = check_curved_undirected(f"r({p}/{q})", *cR, w_H)
        dp_rr = exact_pair_delta_poly(cR, dR, aR, cR_d, dR_d, aR_d, w_H)
        dp_ri0 = exact_pair_delta_poly(cR, dR, aR, cP0, dP0, aP0, w_H)
        dp_ri1 = exact_pair_delta_poly(cR, dR, aR, cP1, dP1, aP1, w_H)
        hfk_r = {d: sp.cancel(v / Vt) for d, v in dp_rr.items()}
        hfk_irr0 = {d: sp.expand(chi(2) * v) for d, v in dp_ri0.items()}
        hfk_irr1 = {d: sp.expand(chi(2) * v) for d, v in dp_ri1.items()}
        dr = sum((-1) ** int(round(d * 2)) * u_to_t(v) for d, v in hfk_r.items()).subs(t, -t)
        di = (
            sum((-1) ** int(round(d * 2)) * u_to_t(v) for d, v in hfk_irr0.items()).subs(t, -t)
            + sum((-1) ** int(round(d * 2)) * u_to_t(v) for d, v in hfk_irr1.items()).subs(t, -t)
        )
        det_r = int(dr.subs(t, -1))
        det_i = int(di.subs(t, -1))
        modd_d_rows.append((p, q, abs(det_r + det_i), abs(det_r - det_i), det_r, det_i))
        print(f"  Q({p:2d}/{q}): det_r={det_r:3d}, det_i={det_i:3d} -> |sum|={abs(det_r+det_i):3d}, |diff|={abs(det_r-det_i):3d}")

    check_linear_det([(p, q, s) for p, q, s, _, _, _ in modd_d_rows], "M_odd_D sum")
    check_linear_det([(p, q, d) for p, q, _, d, _, _ in modd_d_rows], "M_odd_D diff")

    print("\n=== 5. Check |H_1(Sigma_2(N(T + Q(p/q))))| = |p*alpha + q*beta| for ANY tangle T! ===")
    print("  By Dehn filling on Sigma_2(T): H_1(Sigma_2(T)(p/q)) has order |p*a + q*b| (times torsion d)!")
    print("  -> WAIT: Let's check if P(2,-3)'s REAL det satisfies |p*a + q*b| with ZERO nonlinear term!")


if __name__ == "__main__":
    main()
