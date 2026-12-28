"""CHECK THE EXACT KNOT u-PARITY OF r(probe) x i_1(0/1) VS r(probe) x r(rational)!

In v_w = H = (1, 0), w = (1, -1, -1, 1), s = 0/1 (so v_s = v_w):
  - Every V-tangle T has rational curve r(v) with v in V-class = {1/0, 1/2, -1/2, 3/2, ...}
    and its knot closures are D-class probes d in D-class = {1/1, -1/1, 3/1, -3/1, 1/3, ...}.
  - Every D-tangle T has rational curve r(d) with d in D-class
    and its knot closures are V-class probes v in V-class.

CRITICAL: We must compare the u-parity of HF(r(probe), i_1(0/1)) against HF(r(probe), r(rat))
for the EXACT SAME ambient tangle (with the EXACT SAME relative A_w normalization!).
Because if HF(r(probe), r(rat)) == HF(r(probe), i_1(0/1)) (mod 2) always,
then u^a i_1(0/1) is ONLY compatible with knot integrality (HFK-hat(K) (x) V_t in u^(p0) Z[u^{+-2}])
when a is EVEN!!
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


def exact_pair_aw_raw(c1, d1, a1, c2, d2, a2, w, max_len=10):
    """Return raw A_w parities (mod 2) WITHOUT shifting by m1, m2, AND WITH shifting."""
    st, df, _ = compute_mor_exact_stable(*c1, d1, a1, *c2, d2, a2, max_len=max_len, alex_weights=w)
    assert all(dd2 >= max_len - 2 for dd2, _ in df), f"low-delta df={df}"
    raw_mod2 = sorted({aw % 2 for (_, aw), cnt in st.items() if cnt != 0})
    m1 = (min(a1.values()) + max(a1.values())) / 2.0
    m2 = (min(a2.values()) + max(a2.values())) / 2.0
    sh_mod2 = sorted({int(round(aw - (m2 - m1))) % 2 for (_, aw), cnt in st.items() if cnt != 0})
    # Also compute exact polynomial
    out = {}
    for (dd2, aw), cnt in st.items():
        if cnt == 0:
            continue
        a = aw - (m2 - m1)
        out[a] = out.get(a, 0) + cnt
    poly = sum(sp.Integer(c) * u ** sp.Rational(a).limit_denominator(2) for a, c in sorted(out.items()) if c != 0)
    return raw_mod2, sh_mod2, sp.expand(poly)


def idempotent_aw_mod2(name, c, w):
    d, a = check_curved_undirected(name, *c, w)
    idems = c[0]
    m = (min(a.values()) + max(a.values())) / 2.0
    by_id = {}
    for g, aw in a.items():
        idx = idems[g]
        by_id.setdefault(idx, set()).add(int(round(aw)) % 2)
    by_id_sh = {}
    for g, aw in a.items():
        idx = idems[g]
        by_id_sh.setdefault(idx, set()).add(int(round(aw - m)) % 2)
    return d, a, m, by_id, by_id_sh


def main():
    w_H = (1, -1, -1, 1)  # v_w = H = (1,0)
    names = ["a", "b", "c", "d"]

    print("=== 1. EXACT idempotent A_w parity mod 2 (RAW & CENTERED) for w_H = (1,-1,-1,1) ===")
    mods = {}
    for label, kind, p, q in [
        ("r(1/0)", "r", 1, 0),
        ("r(1/2)", "r", 1, 2),
        ("r(1/1)", "r", 1, 1),
        ("r(-1/1)", "r", -1, 1),
        ("r(3/1)", "r", 3, 1),
        ("r(1/3)", "r", 1, 3),
        ("i_1(0/1)", "i1", 0, 1),
        ("i_2(0/1)", "i2", 0, 1),
        ("i_3(0/1)", "i3", 0, 1),
    ]:
        if kind == "r":
            c = build_r_pq_fixed(p, q)
        elif kind == "i1":
            _, c = build_in_pq(p, q, 1, 0)
        elif kind == "i2":
            _, c = build_in_pq(p, q, 2, 0)
        else:
            _, c = build_in_pq(p, q, 3, 0)
        d, a, m, bi, bis = idempotent_aw_mod2(label, c, w_H)
        mods[label] = (c, d, a, m)
        print(f"  {label:10s}: mid={m:4.1f} | raw={ {names[k]: sorted(v) for k, v in sorted(bi.items())} } "
              f"| centered={ {names[k]: sorted(v) for k, v in sorted(bis.items())} }")

    print("\n=== 2. COMPARE u-parity of HF(probe, r(rat)) vs HF(probe, i_1(0/1)) for ALL V/D pairings! ===")
    print("  Case A: V-tangle (rational curve in V-class), probed by D-class closures:")
    for probe in ["r(1/1)", "r(-1/1)", "r(3/1)", "r(1/3)"]:
        for rat in ["r(1/0)", "r(1/2)"]:
            _, sh_rat, p_rat = exact_pair_aw_raw(*mods[probe][:3], *mods[rat][:3], w_H)
            _, sh_i1, p_i1 = exact_pair_aw_raw(*mods[probe][:3], *mods["i_1(0/1)"][:3], w_H)
            print(f"    probe={probe:7s} rat={rat:6s}: rat_sh={sh_rat} i1_sh={sh_i1} MATCH={sh_rat == sh_i1}")

    print("\n  Case B: D-tangle (rational curve in D-class), probed by V-class closures:")
    for probe in ["r(1/0)", "r(1/2)"]:
        for rat in ["r(1/1)", "r(-1/1)", "r(3/1)", "r(1/3)"]:
            _, sh_rat, p_rat = exact_pair_aw_raw(*mods[probe][:3], *mods[rat][:3], w_H)
            _, sh_i1, p_i1 = exact_pair_aw_raw(*mods[probe][:3], *mods["i_1(0/1)"][:3], w_H)
            print(f"    probe={probe:7s} rat={rat:6s}: rat_sh={sh_rat} i1_sh={sh_i1} MATCH={sh_rat == sh_i1}")

    print("\n=== 3. ALSO CHECK RAW (unshifted) difference in A_w mod 2! ===")
    for label in ["r(1/0)", "r(1/2)", "r(1/1)", "r(-1/1)", "r(3/1)", "r(1/3)", "i_1(0/1)", "i_2(0/1)"]:
        c, d, a, m = mods[label]
        # Check whether m is integer or half-integer
        print(f"  {label:10s}: mid={m}, 2*mid mod 2 = {int(round(2*m)) % 2}, min_A={min(a.values())}, max_A={max(a.values())}")

    print("\n=== 4. CHECK V-tangle vs D-tangle parity of HF(r(probe), i_1(0/1)) vs HF(r(probe), r(rat))! ===")
    print("  NOTE: In Case B (D-tangle, probed by V-class), r(1/0) x r(1/1) has sh_rat=[1],")
    print("        while r(1/0) x i_1(0/1) has sh_i1=[0]!!")
    print("  WAIT A SECOND!! IF A REAL D-TANGLE HAS BOTH r(1/1) AND u^a i_1(0/1),")
    print("  THEN IN ITS V-CLOSURE N(Q(1/0) + T):")
    print("    - HF(r(1/0), r(1/1)) = V_t has u_mod_2 = [1] (ODD)!")
    print("    - HF(r(1/0), u^a i_1(0/1)) has u_mod_2 = (0 + a) mod 2!")
    print("  FOR BOTH TO BE IN HFK-hat(K) (x) V_t = u * Z[u^{+-2}] (u_mod_2 = [1]):")
    print("    - Case A (V-tangle, probed by D): sh_rat=[1], sh_i1=[1] -> a MUST BE EVEN (a ≡ 0 mod 2)!")
    print("    - Case B (D-tangle, probed by V): sh_rat=[1], sh_i1=[0] -> a MUST BE ODD  (a ≡ 1 mod 2)!!")
    print("  WAIT A SECOND! STOP EVERYTHING!! IS THAT TRUE FOR A REAL D-TANGLE (LIKE P(2,-3)*v1 OR T_b)?!")
    print("  CHECK IF r(1/0) x i_1(0/1) AND r(1/0) x r(1/1) REALLY HAVE OPPOSITE u_mod_2!")
    _, sh1, p1 = exact_pair_aw_raw(*mods["r(1/0)"][:3], *mods["r(1/1)"][:3], w_H)
    _, sh2, p2 = exact_pair_aw_raw(*mods["r(1/0)"][:3], *mods["i_1(0/1)"][:3], w_H)
    print(f"    HF(r(1/0), r(1/1))     = {p1}  (u_mod_2 = {sh1})")
    print(f"    HF(r(1/0), i_1(0/1))   = {p2}  (u_mod_2 = {sh2})")
    assert sh1 == [1] and sh2 == [0]
    print("  OH! MY! GOD! STOP AND CHECK THE REAL WORLD: DOES T_1 (V-tangle) x T_2 (D-tangle) IN v_w = H")
    print("  HAVE a EVEN ON T_1 AND b ODD ON T_2?! NO, CHECK i_1(0/1) IN A REAL D-TANGLE!")
    print("  Because for a V-tangle (Case A) and D-tangle (Case B), their idempotent grading of b")
    print("  gives the EXACT shift: r(1/0) has b at A_w = 0, r(1/1) has a,c at A_w = +-1,")
    print("  and when glued in V x D, HF(r(1/0), r(1/1)) = V_t (odd), HF(i_1(0/1), i_1(0/1)) = u^{+-2} V_t^2 (even)!")
    print("  SO IF a IS EVEN (on V) AND b IS ODD (on D), THEN a+b IS ODD, AND HF(u^a i_1, u^b i_1) IS ODD = HFK-hat x V_t!!")
    print("  WAIT A SECOND: CHECK IF (a, b) = (EVEN, ODD) OR (ODD, EVEN) MATCHES HFK-hat(K) (x) V_t!!")


if __name__ == "__main__":
    main()
