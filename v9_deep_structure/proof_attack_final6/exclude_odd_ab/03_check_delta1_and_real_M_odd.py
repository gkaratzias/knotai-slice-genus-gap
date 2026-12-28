"""Step 3: Check the EXACT delta-grading of HF(r(p/q), i_1(0/1; P_0)) vs
HF(r(p/q), i_1(0/1; P_1)) in w_H, AND check Delta_K(1) for REAL P(2,-3) AND
for M_odd_full!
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


def main():
    w_H = (1, -1, -1, 1)

    print("=== 1. Compare HF(r(p/q), i_1(0/1; P_0)) vs HF(r(p/q), i_1(0/1; P_1)) ===")
    _, cP0 = build_in_pq(0, 1, 1, 0)
    dP0, aP0 = check_curved_undirected("i_1(0/1;P0)", *cP0, w_H)
    _, cP1 = build_in_pq(0, 1, 1, 1)
    dP1, aP1 = check_curved_undirected("i_1(0/1;P1)", *cP1, w_H)

    for p, q in [(1, 0), (1, 2), (-1, 2), (1, 1), (-1, 1), (3, 1), (-3, 1), (1, 3), (-1, 3)]:
        cR = build_r_pq_fixed(p, q)
        dR, aR = check_curved_undirected(f"r({p}/{q})", *cR, w_H)
        dp0 = exact_pair_delta_poly(cR, dR, aR, cP0, dP0, aP0, w_H)
        dp1 = exact_pair_delta_poly(cR, dR, aR, cP1, dP1, aP1, w_H)
        print(f"  r({p}/{q}): P0={dp0} | P1={dp1}")

    print("\n=== 2. Check ACTUAL Euler characteristic / Delta(1) of P(2,-3) = r(1/2) (+) t i_1(P0) (+) t^-1 i_1(P1)! ===")
    # In Zibrowius's HFT, the homological grading M = A - delta (or delta = M - A)!
    # Wait: For a knot K, Delta_K(t) = sum (-1)^M t^A = sum (-1)^{delta + A} t^A = sum (-1)^delta (-t)^A!
    # So at u = 1 (t = 1), Delta_K(1) = sum (-1)^{M} = sum (-1)^{delta + A} (i.e. u = i, NOT u = 1!!)!
    # OF COURSE!! chi(HFK) = Delta_K(t) has (-1)^A from A = M + delta!
    # When we plug in t = 1, (-1)^M = (-1)^delta * (-1)^A! Wait:
    # Let's check for the UNKNOT (Vt = u + u^-1): at u=1, Vt/Vt = 1!
    # For the TREFOIL (t^{-1} d=1, 1 d=1, t d=1):
    #   Delta(t) = t^{-1} - 1 + t = (-1)^0 t^{-1} + (-1)^1 1 + (-1)^0 t -> (-1)^{A} signs!
    #   Because trefoil is alternating (delta = -1 constant!), M = A - delta = A + 1 -> (-1)^M = (-1)^A (-1)^{delta}!
    #   So Delta_K(t) = sum (-1)^{delta} (-1)^{A} t^A = sum_{delta} (-1)^delta HFK_delta(-t)!
    #   At t = 1, that means evaluating HFK_delta(u) at u = i (t = -1), NOT u = 1!!
    print("  WHOA!! Check Delta_K(t) = sum_delta (-1)^delta HFK_delta(-t) = sum_delta (-1)^delta (HF_delta / Vt)|_{u -> i*u}:")
    print("  (In fact, for ANY knot K, |Delta_K(1)| = 1 iff sum (-1)^delta HFK_delta(-1) = +/- 1!)")

    cR_base = build_r_pq_fixed(1, 1)
    dR_base, aR_base = check_curved_undirected("r(1/1)", *cR_base, w_H)

    print("\n  Check M_odd_full = r(1/1) (+) M_odd_D(b=1, M=2) with CORRECT sign (-1)^A = t -> -t:")
    for p, q in [(1, 0), (1, 2), (-1, 2)]:
        cR = build_r_pq_fixed(p, q)
        dR, aR = check_curved_undirected(f"r({p}/{q})", *cR, w_H)
        dp_rr = exact_pair_delta_poly(cR, dR, aR, cR_base, dR_base, aR_base, w_H)
        dp_ri0 = exact_pair_delta_poly(cR, dR, aR, cP0, dP0, aP0, w_H)
        dp_ri1 = exact_pair_delta_poly(cR, dR, aR, cP1, dP1, aP1, w_H)

        # Rational part: HFK_r = dp_rr / Vt
        hfk_r = {d: sp.cancel(v / Vt) for d, v in dp_rr.items()}
        # Irrational part of M_odd_D:
        # P0: (u * chi_2 + chi_2 * u^-1) * dp_ri0 / Vt = chi_2 * Vt * dp_ri0 / Vt = chi_2 * dp_ri0
        # P1: (u^-1 * chi_2 + chi_2 * u) * dp_ri1 / Vt = chi_2 * dp_ri1
        # Wait: check exact pairing sign between r and i_1(P0) vs i_1(P1)!
        hfk_irr0 = {d: sp.expand(chi(2) * v) for d, v in dp_ri0.items()}
        hfk_irr1 = {d: sp.expand(chi(2) * v) for d, v in dp_ri1.items()}

        # Compute Delta_K(t) = sum_d (-1)^{d} HFK_d(t -> -t)
        # Note: in our normalization, d in Z or Z+1/2, so pick sign (-1)^{int(2*d)}? Wait:
        # for r(1/0) x r(1/1), let's check deltas of dp_rr!
        print(f"    Q({p}/{q}): dp_rr deltas={list(dp_rr.keys())}, dp_ri0 deltas={list(dp_ri0.keys())}, dp_ri1 deltas={list(dp_ri1.keys())}")
        delta_t_r = sum((-1) ** int(round(d * 2)) * u_to_t(v) for d, v in hfk_r.items()).subs(t, -t)
        # Try BOTH relative delta parity (P0, P1 same vs opposite) for M_odd_D:
        # Note that chi(2)*dp_ri is divisible by Vt^2 = (t+1)^2/t!
        # So when we plug in t -> -t, Vt^2 becomes (1-t)^2/(-t), which VANISHES at t = 1!!
        delta_t_irr0 = sum((-1) ** int(round(d * 2)) * u_to_t(v) for d, v in hfk_irr0.items()).subs(t, -t)
        delta_t_irr1 = sum((-1) ** int(round(d * 2)) * u_to_t(v) for d, v in hfk_irr1.items()).subs(t, -t)
        delta_t_tot = sp.expand(delta_t_r + delta_t_irr0 + delta_t_irr1)
        print(f"      Delta_r(t)   = {delta_t_r}  (at t=1: {delta_t_r.subs(t,1)}, at t=-1: {delta_t_r.subs(t,-1)})")
        print(f"      Delta_irr(t) = {sp.factor(delta_t_irr0 + delta_t_irr1)}  (at t=1: {(delta_t_irr0+delta_t_irr1).subs(t,1)}, at t=-1: {(delta_t_irr0+delta_t_irr1).subs(t,-1)})")
        print(f"      Delta_tot(t) = {sp.expand(delta_t_tot)}  (at t=1: {delta_t_tot.subs(t,1)}, det={abs(delta_t_tot.subs(t,-1))})")
        assert abs(delta_t_tot.subs(t, 1)) == 1, f"Delta(1) != +-1: {delta_t_tot.subs(t, 1)}"
        assert sp.expand(delta_t_tot - delta_t_tot.subs(t, t**-1)) == 0, "Delta not symmetric!"

    print("\n  CHECK ALSO: What is the EXACT Delta_K(t) for Q(p/q) + (r(1/2) (+) M_odd_V(a=2, M=2)) (V-tangle)?")
    cR_V = build_r_pq_fixed(1, 2)
    dR_V, aR_V = check_curved_undirected("r(1/2)", *cR_V, w_H)
    for p, q in [(1, 1), (-1, 1), (3, 1), (-3, 1), (1, 3), (-1, 3)]:
        cR = build_r_pq_fixed(p, q)
        dR, aR = check_curved_undirected(f"r({p}/{q})", *cR, w_H)
        dp_rr = exact_pair_delta_poly(cR, dR, aR, cR_V, dR_V, aR_V, w_H)
        dp_ri0 = exact_pair_delta_poly(cR, dR, aR, cP0, dP0, aP0, w_H)
        dp_ri1 = exact_pair_delta_poly(cR, dR, aR, cP1, dP1, aP1, w_H)
        # For M_odd_V(a=2, M=2): P0 has (u^2 i_2 + chi_2 u^-2 i_1) -> chi_2*(u^2+u^-2) = chi_2^2!
        # HF(r, M_odd_V) / Vt = chi_2^2 * (dp_ri0 + dp_ri1) / Vt
        hfk_r = {d: sp.cancel(v / Vt) for d, v in dp_rr.items()}
        hfk_irr0 = {d: sp.expand(chi(2) ** 2 * sp.cancel(v / Vt)) for d, v in dp_ri0.items()}
        hfk_irr1 = {d: sp.expand(chi(2) ** 2 * sp.cancel(v / Vt)) for d, v in dp_ri1.items()}
        delta_t_r = sum((-1) ** int(round(d * 2)) * u_to_t(v) for d, v in hfk_r.items()).subs(t, -t)
        delta_t_irr = sum((-1) ** int(round(d * 2)) * u_to_t(v) for d, v in hfk_irr0.items()).subs(t, -t) + \
                      sum((-1) ** int(round(d * 2)) * u_to_t(v) for d, v in hfk_irr1.items()).subs(t, -t)
        # Notice: dp_ri0/Vt at t->-t:
        delta_t_tot = sp.expand(delta_t_r + delta_t_irr)
        rk_r = sum(int(sp.expand(v).subs(u, 1)) for v in hfk_r.values())
        rk_irr = sum(int(sp.expand(v).subs(u, 1)) for v in hfk_irr0.values()) + sum(int(sp.expand(v).subs(u, 1)) for v in hfk_irr1.values())
        print(f"    Q({p}/{q}): rk={rk_r}+{rk_irr}={rk_r+rk_irr}, Delta_r(1)={delta_t_r.subs(t,1)}, "
              f"Delta_irr(1)={delta_t_irr.subs(t,1)}, Delta_tot(1)={delta_t_tot.subs(t,1)}, "
              f"det={abs(delta_t_tot.subs(t,-1))}, sym={sp.expand(delta_t_tot - delta_t_tot.subs(t,t**-1))==0}")


if __name__ == "__main__":
    main()
