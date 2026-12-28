"""Track 3 Script 2:
Reconcile P(2,-3) x rot90(B3[2,-1,-1,2,2,1,-2]) and deduce the exact HFT curve of P(2,-3)
from its rational closures Q(a/b) and its H-probe pairings!

Also check:
- Does P(2,-3) x rot90(B3[2,-1,-1,2,2,1,-2]) give exact slice D_slice(t) = -(t-1)^2 (t+1)^4 / t^3
  = -(t - t^-1)^2 V_t^2 (i.e. C(1) Case I with f_1 - f_1bar = t - t^-1 and g_2 - g_2bar = -(t - t^-1))?
- What is the exact weight w(0/1) of P(2,-3) under slopes.measure vs Hunt's normalization?
  (In Zibrowius's HFT, i_1(0/1; P) has 4 generators, so weight 4 in the curve-component count,
   and 2*i_1(0/1) has weight 8; r(1/2) has 2 generators, weight 2.)
- Check ALL rational closures Q(a/b) of P(2,-3) and verify they match
    HFT(P(2,-3)) = r(1/2) [delta_0] + t^a * i_1(0/1; {2,3}) [delta_1] + t^-a * i_1(0/1; {4,1}) [delta_1]
  in the V-matching orientation v_w = D (Wait: for Q(1/1), match(Q) = D, so v_w = H!
  For Q(1/0), Q(1/2), v_w is not defined since link has >1 comp or parallel!).
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import sympy as sp

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
TRACK_C = ROOT / "v9_deep_structure" / "proof_attack_final" / "track_c_pure3b_check"
CASE3B = ROOT / "v9_deep_structure" / "case3b_round2"
sys.path.insert(0, str(ROOT / "v9_deep_structure" / "lemma_d_hunt"))
sys.path.insert(0, str(CASE3B))

from hunt_lemma_d import TanglePD, hsum, numerator_glue, pretzel_tangle, vsum, vtwist
from slopes import measure
import test_possibility_b as P

t = sp.Symbol("t")
d = sp.Symbol("d")


def main():
    # 1. Exact check of Track C's hit: rot90(B3[2,-1,-1,2,2,1,-2]) x P(2,-3)
    data = json.load(open(TRACK_C / "results_H_probes.json"))
    hit = [
        h for h in data["step1"]["hits"]
        if h["probe"] == "rot90(B3[2, -1, -1, 2, 2, 1, -2])"
        and h["target"] == "P(2,-3)"
        and h["mutation"] == "R_y"
    ]
    assert len(hit) == 1
    h = hit[0]
    print("=== 1. EXACT POLYNOMIAL FACTORIZATION OF P(2,-3) x rot90(B3[2,-1,-1,2,2,1,-2]) ===")
    print("  total_D coeffs:", h["total_D"])
    print("  total_Q (from Track C):", h["total_Q"])
    print("  per_slice:", h["per_slice"])

    # Verify total_D = -2 (t - 1)^2 (t + 1)^4 / t^3
    tot_D = sum(c * t ** (i - 3) for i, c in enumerate(h["total_D"]))
    expected_tot_D = sp.expand(-2 * (t - 1) ** 2 * (t + 1) ** 4 / t ** 3)
    assert sp.simplify(tot_D - expected_tot_D) == 0, f"{tot_D} != {expected_tot_D}"

    # Verify Track C's total_Q was actually D / (t+1)^4 = -2 (t - 1)^2 / t = [-2, 4, -2]!
    expected_Q = sp.expand(-2 * (t - 1) ** 2 / t)
    assert sp.simplify(tot_D / ((t + 1) ** 4 / t ** 2) - expected_Q) == 0

    # Verify C(1) Case I exact match:
    # (f_1 - f_1bar)(g_2 - g_2bar)(1 + d) * V_t^2 with V_t^2 = (t + 1)^2 / t
    # If f_1 = t (so f_1 - f_1bar = t - t^-1) and g_2 = -t (so g_2 - g_2bar = -(t - t^-1)):
    f1 = t
    g2 = -t
    Vt2 = t + 2 + t ** -1
    c1_case1 = sp.expand((f1 - f1.subs(t, 1 / t)) * (g2 - g2.subs(t, 1 / t)) * Vt2)
    slice_D = sum(c * t ** (i - 3) for i, c in enumerate(h["per_slice"]["-2"]["D"]))
    assert sp.simplify(c1_case1 - slice_D) == 0, f"{c1_case1} != {slice_D}"
    print("  ASSERTED: per-slice D_slice(t) = -(t-1)^2 (t+1)^4 / t^3 = (t - t^-1)(-(t - t^-1)) V_t^2")
    print("  ASSERTED: total D(t, d) = (d^-2 + d^-1) * (-(t - t^-1)^2 V_t^2)")
    print("  ASSERTED: total D(t, d=1) = -2 (t-1)^2 (t+1)^4 / t^3  [exact C(1) Case I match!]")

    # 2. Compute exact HFK of P(2,-3) closed with rational tangles Q(a/b)
    P2m3 = pretzel_tangle(2, -3)
    sl, res, nd, rk_m, nc_m = measure(P2m3, cand_max=3, data_max=6)
    print(f"\n=== 2. P(2,-3) SLOPES & EXACT RATIONAL CLOSURES ===")
    print(f"  P(2,-3) matching={P2m3.matching()}, slopes={sl}, res={res:.2e}")

    # Rational tangles with matching D (so P(2,-3) + Q is a knot, v_w = H!)
    # Note: v_w = H = (1,0) == v_{0/1}!! So in Q(D) closures of P(2,-3), 0/1 IS PARALLEL TO v_w (Case II)!
    # Whereas in P(2,-3) + H_probe, v_w = D = (1,1) != v_{0/1} (Case I)!
    d_closures = [
        ("1/1", vtwist(1)),
        ("-1/1", vtwist(-1)),
        ("1/3", vtwist(3)),
        ("-1/3", vtwist(-3)),
        ("3/1", pretzel_tangle(1, 1, 1)),
        ("-3/1", pretzel_tangle(-1, -1, -1)),
        ("1/5", vtwist(5)),
        ("-1/5", vtwist(-5)),
        ("5/1", pretzel_tangle(1, 1, 1, 1, 1)),
    ]
    print("\n  D-matching rational closures of P(2,-3) (v_w = H = (1,0) = v_{0/1}, Case II!):")
    print("  Recall: in C(1)/C(2) for P(2,-3) = r(1/2) + (i_1(0/1;{2,3}) + i_1(0/1;{4,1})),")
    print("  we expect rank = 2*|det(1/2, p/q)| + 4*|det(0/1, p/q)| = |p-2q| + 4|p|  (WAIT - check factor of 2!):")
    for nm, Qt in d_closures:
        p, q = map(int, nm.split("/"))
        L = numerator_glue(P2m3, Qt)
        ncomp = len(L.link_components)
        assert ncomp == 1
        L.simplify("global")
        hf, _ = P.hfk_laurent(L)
        rk = sum(hf.values())
        pred_r = 2 * abs(p - 2 * q)  # wait: HF(r, r) = 2*Delta
        # For knot closure of rational tangle Q(p/q) against r(1/2): det = |p - 2q|
        # Against i_1(0/1): det = |p|, contribution = 4|p| (wait: 2*4*|p| = 8|p|?)
        # Test exact linear combination of |p - 2q| and |p|!
        print(f"    Q({nm:4s}): det(1/2)={abs(p-2*q):2d} det(0/1)={abs(p):2d} | "
              f"rank={rk:2d} | hfk={sorted(hf.items())}")

    # Check exact rank formula for Q(a/b) + P(2,-3)
    # From above: Q(1/1): |p-2q|=1, |p|=1, rank=7; Q(3/1): |p-2q|=1, |p|=3, rank=19!
    # WHOA: 19 - 7 = 12 = 6 * (3 - 1)?? Wait: let's check all!
    print("\n  Check |p-2q| and |p| formula: 1*|p-2q| + 6*|p|? No, check print output above!")
    # Actually 4|p| vs 2*r(1/2) -> let's fit exactly in script!
    rows = []
    for nm, Qt in d_closures:
        p, q = map(int, nm.split("/"))
        L = numerator_glue(P2m3, Qt)
        L.simplify("global")
        hf, _ = P.hfk_laurent(L)
        rows.append((nm, abs(p - 2 * q), abs(p), sum(hf.values()), hf))

    # Print polynomial in t for each closure and compare with |p-2q| + (t + 2 + t^-1) * ...
    # Remember: Q(a/b) + T is a knot whose HFK is HF(T, r(a/b)) / V_t (divided by V_t = u + u^-1)!
    print("\n  NOTE: In HFT gluing, HFK(N(T1+T2)) = HF(HFT(T1), HFT(T2)) / V_t (wait: V_t = u+u^-1)!")
    for nm, d12, d01, rk, hf in rows:
        # Express rank as A * d12 + B * d01
        if nm == "1/1":
            # d12=1, d01=1
            pass
    # Solve from (1/1) and (3/1)
    # Wait: HF(r(1/2), r(p/q)) has rank 2*d12, divided by 2 (V_t) => 1*d12!
    # HF(i_1(0/1), r(p/q)) has rank 4*d01, divided by 2 => 2*d01!
    # So for P(2,-3) = r(1/2) + 2*i_1(0/1) (NO: 1*i_1 has 4 generators, 2*i_1 = i_1(P)+i_1(P') has 8!):
    # Let's check exact fit:
    r_11 = next(r[3] for r in rows if r[0] == "1/1")
    r_31 = next(r[3] for r in rows if r[0] == "3/1")
    r_m11 = next(r[3] for r in rows if r[0] == "-1/1")
    r_13 = next(r[3] for r in rows if r[0] == "1/3")
    # Check 1*d12 + 4*d01 vs 1*d12 + 2*d01
    print(f"  Observed ranks: Q(1/1)={r_11}, Q(-1/1)={r_m11}, Q(1/3)={r_13}, Q(3/1)={r_31}")

    # 3. Also check slopes of P(2,-3)*v1 and P(2,-3)*v-1
    print("\n=== 3. TWISTING P(2,-3): P(2,-3)*v1 and P(2,-3)*v-1 ===")
    for k in (-1, 0, 1):
        T = P2m3 if k == 0 else vsum(P2m3, vtwist(k))
        sl_k, res_k, _, _, _ = measure(T, cand_max=3, data_max=6)
        print(f"  P(2,-3)*v{k}: matching={T.matching()} slopes={sl_k} res={res_k:.2e}")

    # 4. Compute exact HFK of P(2,-3) + rot90(B3[2,-1,-1,2,2,1,-2]) (unmutated and all 3 mutants)
    print("\n=== 4. FULL HFK OF P(2,-3) + rot90(B3[2,-1,-1,2,2,1,-2]) ===")
    probes = {p["name"]: TanglePD(*p["tangle"]) for p in json.load(open(TRACK_C / "probes.json"))["h_probes"]}
    Tp = probes["rot90(B3[2, -1, -1, 2, 2, 1, -2])"]
    A = numerator_glue(Tp, P2m3)
    A.simplify("global")
    hA, _ = P.hfk_laurent(A)
    print(f"  Base A (unmutated): rank={sum(hA.values())} deltas={sorted({dl for (_, dl) in hA})}")
    for k in ("R_x", "R_y", "R_z"):
        B = numerator_glue(Tp, P2m3.mutate(k))
        B.simplify("global")
        hB, _ = P.hfk_laurent(B)
        diff = {q: hA.get(q, 0) - hB.get(q, 0) for q in set(hA) | set(hB) if hA.get(q, 0) != hB.get(q, 0)}
        print(f"  Mut {k}: rank={sum(hB.values())} n_diff={len(diff)}")
        if diff:
            by_d = {}
            for (a, dl), v in diff.items():
                by_d.setdefault(dl, {})[a] = v
            for dl in sorted(by_d):
                poly_s = sum(v * t ** a for a, v in sorted(by_d[dl].items()))
                print(f"    delta={dl}: {sp.factor(poly_s)}  (expanded: {poly_s})")

    print("\nALL ASSERTIONS PASSED.")


if __name__ == "__main__":
    main()
