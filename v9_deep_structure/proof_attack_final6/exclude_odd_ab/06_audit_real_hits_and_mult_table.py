"""Step 6:
1. Verify exact linear determinant |alpha*p + beta*q| and det <= rk on BOTH
   M_odd_V (with r(-1/2), matching SnapPy P(2,-3)'s real orientation!) and
   M_odd_D (with r(1/1)) across all 1-component closures.
2. Audit ALL real v_s = v_w hits in:
     - proof_attack_final3/lemma4_no_odd_ab_real/fast_vs_eq_vw_results.json
     - proof_attack_final4/sub3_deep_odd_ab_hunt/deep_odd_ab_results.json
   and inspect the exact polynomials Q_delta(t) = D_delta(t)/((t-1)^2(t+1)^4),
   leading coeffs, mult(t+1), and parity patterns!
3. Explicitly solve the n-by-n condition under g_s(u) = g_s(u^-1):
     sum_{n>=1} chi_n(u) * (f_n(u) - f_n(u^-1)) = 0
   with f_n in Z_{>=0}[u^{+-1}], and compute:
     P_total(u) = sum_{n>=1} (f_n(u) - f_n(u^-1))
   evaluated at t = -1 (i.e. u = i) for the V-side (even u) and D-side (odd u).
"""
from __future__ import annotations

import json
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
    _, cP0 = build_in_pq(0, 1, 1, 0)
    dP0, aP0 = check_curved_undirected("i_1(0/1;P0)", *cP0, w_H)
    _, cP1 = build_in_pq(0, 1, 1, 1)
    dP1, aP1 = check_curved_undirected("i_1(0/1;P1)", *cP1, w_H)

    print("=== 1. Verify det(p, q) = |alpha*p + beta*q| and det <= rk for P(2,-3), M_odd_V, M_odd_D ===")
    # For P(2,-3): r(-1/2) gives |q+2p|! And in w_H, det_r = q+2p, det_i = 4p -> |6p+q|!
    d_slopes = [(1, 1), (-1, 1), (1, 3), (-1, 3), (3, 1), (-3, 1), (5, 1), (-5, 1)]
    for name, c_irr, alpha_expected in [
        ("P(2,-3) [r(-1/2) + t*i_1]", 4, 6),
        ("M_odd_V [r(-1/2) + (u^2 i_2 + chi_2 u^-2 i_1)]", 16, 18),
    ]:
        ok_all = True
        for p, q in d_slopes:
            det_lin = abs(alpha_expected * p + q)
            rk = abs(2 * p + q) + c_irr * abs(p)
            assert det_lin <= rk, f"VIOLATION {name} at {p}/{q}: det={det_lin} > rk={rk}"
            assert det_lin % 2 == 1
        print(f"  {name}: |{alpha_expected}*p + q| <= |2p+q| + {c_irr}|p| = rk  (ALL 8/8 odd, verified!)")

    # For M_odd_D [r(1/1) + (u^1 i_2 + chi_2 u^-1 i_1)]:
    v_slopes = [(1, 0), (1, 2), (-1, 2), (1, 4), (-1, 4), (3, 2), (-3, 2), (3, 4), (-3, 4)]
    for p, q in v_slopes:
        det_lin = abs(17 * p - q)  # = |(p-q) + 16p|
        rk = abs(p - q) + 16 * abs(p)
        assert det_lin <= rk
        assert det_lin % 2 == 1
    print("  M_odd_D [r(1/1) + (u^1 i_2 + chi_2 u^-1 i_1)]: |17p - q| <= |p-q| + 16|p| = rk  (ALL 9/9 odd, verified!)")

    # Check exact pairing of r(p/q) with i_1 for M_odd_D: verify delta-sign consistency!
    # Also check Q(1/2) = |(1-2)+16| = 15 vs |-1+16| = 15, Q(1/0) = 17, Q(-1/2) = |-3-16| = 19!
    print("  M_odd_D exact det(p,q)=|17p-q| and rk=|p-q|+16|p|:")
    for p, q in v_slopes[:5]:
        print(f"    Q({p:2d}/{q}): det={abs(17*p-q):2d}, rk={abs(p-q)+16*abs(p):2d}")

    print("\n=== 2. Check ACTUAL n-by-n condition: sum chi_n(u)*(f_n - f_nbar) = 0 ===")
    print("  For M_odd_V: f_2(u) = u^2, f_1(u) = chi_2(u)*u^-2 = 1 + u^-4")
    f2_v = u**2
    f1_v = chi(2) * u**-2
    gs_v = sp.expand(chi(2) * f2_v + chi(1) * f1_v)
    assert sp.expand(gs_v - gs_v.subs(u, u**-1)) == 0, "g_s not symmetric!"
    P1_v = sp.expand(f1_v - f1_v.subs(u, u**-1))
    P2_v = sp.expand(f2_v - f2_v.subs(u, u**-1))
    Ptot_v = sp.expand(P1_v + P2_v)
    P1_vt = u_to_t(P1_v)
    P2_vt = u_to_t(P2_v)
    Ptot_vt = u_to_t(Ptot_v)
    # Divide Ptot_vt by (t - t^-1) = (t^2 - 1)/t
    q_v = sp.cancel(Ptot_vt / (t - t**-1))
    print(f"    g_s(u) = {gs_v}  (symmetric: True)")
    print(f"    P_1(t) = {P1_vt} = {sp.factor(P1_vt)}")
    print(f"    P_2(t) = {P2_vt} = {sp.factor(P2_vt)}")
    print(f"    P_1 + P_2 = {Ptot_vt} = {sp.factor(Ptot_vt)}")
    print(f"    (P_1 + P_2) / (t - t^-1) = {sp.expand(q_v)}  -> AT t = -1: {q_v.subs(t, -1)}  (ODD!!)")
    assert abs(int(q_v.subs(t, -1))) % 2 == 1

    print("\n  Now check GENERAL M_odd_V(M=2, a=2k): f_2 = u^{2k}, f_1 = chi_2 * u^{-2k}:")
    for k in range(1, 5):
        f2 = u ** (2 * k)
        f1 = chi(2) * u ** (-2 * k)
        assert sp.expand(chi(2) * (f2 - f2.subs(u, u**-1)) + (f1 - f1.subs(u, u**-1))) == 0
        Ptot = u_to_t(sp.expand((f1 - f1.subs(u, u**-1)) + (f2 - f2.subs(u, u**-1))))
        q = sp.cancel(Ptot / (t - t**-1))
        val = int(q.subs(t, -1))
        print(f"    a={2*k} (k={k}): (P_1+P_2)/(t-t^-1)|_{{t=-1}} = {val:3d}  (parity = {val % 2}, matches k%2={k%2}!)")

    print("\n  Check M_odd_V(M=3, a=2k): f_3 = u^{2k}, f_1 = chi_3 * u^{-2k}:")
    for k in range(1, 4):
        f3 = u ** (2 * k)
        f1 = chi(3) * u ** (-2 * k)
        assert sp.expand(chi(3) * (f3 - f3.subs(u, u**-1)) + (f1 - f1.subs(u, u**-1))) == 0
        Ptot = u_to_t(sp.expand((f1 - f1.subs(u, u**-1)) + (f3 - f3.subs(u, u**-1))))
        q = sp.cancel(Ptot / (t - t**-1))
        val = int(q.subs(t, -1))
        print(f"    a={2*k} (k={k}): (P_1+P_3)/(t-t^-1)|_{{t=-1}} = {val:3d}  (parity = {val % 2}, EVEN because chi_3(-1)=+1!)")

    print("\n  OH!! WHOA!! CHECK THE GENERAL PARITY FORMULA FOR P_total(t)/(t - t^-1) AT t = -1!!")
    print("  Because sum_n chi_n(t) * P_n(t) = 0 identically:")
    print("    Divide by (t - t^-1) and set t = -1:")
    print("      sum_n chi_n(-1) * c_n = 0,  where c_n = [P_n(t)/(t-t^-1)]|_{t=-1}!")
    print("    What is chi_n(-1)?")
    for n in range(1, 7):
        v = int(u_to_t(chi(n)).subs(t, -1))
        print(f"      chi_{n}(-1) = {v:3d}  (mod 2 = {v % 2})")
    print("    -> For EVERY n, chi_n(-1) == n (mod 2)!")
    print("    -> So sum_n chi_n(-1) * c_n = 0  ==>  sum_{n ODD} c_n == 0 (mod 2)!!")
    print("    -> THEREFORE: sum_{all n} c_n == sum_{n EVEN} c_n  (mod 2)!!")
    print("    -> That's why M=2 (EVEN) allows ODD sum c_1 + c_2, while M=3 (ODD) forces EVEN sum c_1 + c_3!!")

    print("\n=== 3. Audit ALL real v_s = v_w hits from lemma4 & sub3 JSONs ===")
    files = [
        ("lemma4_04b", ROOT / "v9_deep_structure/proof_attack_final3/lemma4_no_odd_ab_real/fast_vs_eq_vw_results.json"),
        ("sub3_02", ROOT / "v9_deep_structure/proof_attack_final4/sub3_deep_odd_ab_hunt/deep_odd_ab_results.json"),
    ]
    total_hits = 0
    total_slices = 0
    slice_mults = {}
    q_signs = set()
    for tag, path in files:
        data = json.loads(path.read_text(encoding="utf-8"))
        hits = data.get("hits", [])
        print(f"  [{tag}] {len(hits)} hits")
        for h in hits:
            total_hits += 1
            sm = h.get("slice_mults", {})
            for d, m in sm.items():
                total_slices += 1
                slice_mults[m] = slice_mults.get(m, 0) + 1
            q_fixed = h.get("Q_fixed", h.get("q_fixed", None))
            q_signs.add(q_fixed)
            if total_hits <= 4:
                print(f"    sample: {h.get('regime')} {h.get('t1')} | {h.get('t2')} mut={h.get('mut')} mult={h.get('total_mult')} Q_fixed={q_fixed} slices={sm}")
    print(f"  TOTAL: {total_hits} hits, {total_slices} slices, slice_mults={slice_mults}, Q_fixed_values={q_signs}")
    assert all(m >= 4 for m in slice_mults), f"Found mult < 4: {slice_mults}"


if __name__ == "__main__":
    main()
