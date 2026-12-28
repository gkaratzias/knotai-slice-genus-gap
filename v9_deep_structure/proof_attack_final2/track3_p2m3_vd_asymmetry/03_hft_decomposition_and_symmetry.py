"""Track 3 Script 3:
1. Compute the exact HFT linear combination of r(1/2) and i_n(0/1) for P(2,-3) matching ALL 9
   rational closures Q(a/b) in Script 2 (and checking the exact sign convention of numerator_glue!).
2. Extract the exact D_slice(t) polynomials for:
     - rot90(B3P[1, -2, -2, -2]) x P(2,-3)*v1[D]           (v_w = V, R_x, R_y != 0, R_z = 0)
     - rot90(B3[1, 2, -1, 2, 1, -2, 1, -2]) x P(2,-3)*v1[D] (v_w = V, R_x, R_y != 0, R_z = 0)
     - rot90(B3[2, -1, -1, 2, 2, 1, -2]) x P(2,-3)[V]       (v_w = D, R_y, R_z != 0, R_x = 0)
     - rot90(B3[2, -1, -1, 2, 2, 1, -2]) x P(2,-3)*v1[D]    (v_w = V, R_x, R_y != 0, R_z = 0)
   Divide each by (f_1 - f_1bar) * V_t^2 = (t - t^-1) * (t + 2 + t^-1) to READ OFF the exact
   (g_1 - g_1bar) of each probe in BOTH v_w = V and v_w = D!
3. Check the exact tangle-level symmetry of the 3 probes (is_isometric_to on their rational
   closures with R_x, R_y, R_z mutated probes, and check if rot90(B3P) is symmetric under
   any orientation-preserving mutation).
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

from hunt_lemma_d import TanglePD, numerator_glue, pretzel_tangle, vsum, vtwist
import test_possibility_b as P

t = sp.Symbol("t")


def poly_from_dict(d: dict[int, int]) -> sp.Expr:
    return sum(v * t ** a for a, v in d.items() if v != 0)


def check_p2m3_closures():
    print("=== 1. EXACT HFT FIT FOR P(2,-3) ACROSS 9 D-MATCHING CLOSURES ===")
    P2m3 = pretzel_tangle(2, -3)
    closures = [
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
    # Check which rational slope sign convention matches P(2,-3):
    # vtwist(k) has crossing sign -> check rank of numerator_glue(P(2,-3), Q) against:
    #   rank = |det(s_r, s_Q)| + B * |det(0/1, s_Q)|
    # Test s_r in {(1,2), (-1,2), (2,1), (-2,1)} and both Q slope signs (+p/q, -p/q)
    data = []
    for nm, Qt in closures:
        p, q = map(int, nm.split("/"))
        L = numerator_glue(P2m3, Qt)
        L.simplify("global")
        hf, _ = P.hfk_laurent(L)
        data.append((nm, p, q, sum(hf.values()), hf))

    for sr_name, sr in [("1/2", (1, 2)), ("-1/2", (-1, 2)), ("2/1", (2, 1)), ("-2/1", (-2, 1))]:
        for qsign in (+1, -1):
            for B in (2, 4, 6):
                ok = True
                for nm, p, q, rk, _ in data:
                    pq = (qsign * p, q)
                    pred = abs(sr[0] * pq[1] - sr[1] * pq[0]) + B * abs(pq[0])
                    if pred != rk:
                        ok = False
                        break
                if ok:
                    print(f"  EXACT RANK FIT: s_r = {sr_name}, qsign = {qsign:+d}, B = {B}  (rank = |det(s_r, Q)| + {B}|p|)")
    # Also check exact rank formula with 2*i_1(0/1) where Q(a/b) has |p| copies of (u+u^-1)^2
    # Wait: what is the actual linear fit (A*|det(sr, Q)| + B*|p|)?
    for sr_name, sr in [("1/2", (1, 2)), ("-1/2", (-1, 2)), ("2/1", (2, 1)), ("-2/1", (-2, 1))]:
        for qsign in (+1, -1):
            for A in (1, 2):
                for B in (2, 3, 4, 5, 6):
                    if all(A * abs(sr[0] * q - sr[1] * qsign * p) + B * abs(p) == rk for _, p, q, rk, _ in data):
                        print(f"  EXACT LINEAR FIT: s_r={sr_name} qsign={qsign:+d} A={A} B={B}")
    # Also check actual det(1/2, p/q) for vtwist(k) directly: remember vtwist(k) glued to h_id(0/1) gives (2,k) torus link!
    print("  NOTE: In vtwist(k), rank(Q) for k=1,3,5 vs pretzel(1,1,1) vs pretzel(1,1,1,1,1):")
    for nm, p, q, rk, hf in data:
        # Check residual rk - |p - 2q| and rk - |p + 2q|
        print(f"    Q({nm:4s}): rk={rk:2d}  |p-2q|={abs(p-2*q):2d}  |p+2q|={abs(p+2*q):2d}  |p|={abs(p):2d}  "
              f"rk-4|p|={rk-4*abs(p):2d}  rk-6|p|={rk-6*abs(p):2d}  rk-2|p|={rk-2*abs(p):2d}")


def check_g_minus_gbar():
    print("\n=== 2. EXTRACTING EXACT (g_1 - g_1bar) OF EACH PROBE IN v_w = D AND v_w = V ===")
    probes = {p["name"]: TanglePD(*p["tangle"]) for p in json.load(open(TRACK_C / "probes.json"))["h_probes"]}
    P2m3 = pretzel_tangle(2, -3)
    P2m3_v1 = vsum(P2m3, vtwist(1))
    assert P2m3.matching() == ("V", 0)
    assert P2m3_v1.matching() == ("D", 0)

    denom = sp.expand((t - t ** -1) * (t + 2 + t ** -1))  # (f1 - f1bar) * V_t^2
    cases = [
        ("rot90(B3P[1, -2, -2, -2])", P2m3, "V", "R_y"),
        ("rot90(B3P[1, -2, -2, -2])", P2m3_v1, "D", "R_x"),
        ("rot90(B3[1, 2, -1, 2, 1, -2, 1, -2])", P2m3, "V", "R_y"),
        ("rot90(B3[1, 2, -1, 2, 1, -2, 1, -2])", P2m3_v1, "D", "R_x"),
        ("rot90(B3[2, -1, -1, 2, 2, 1, -2])", P2m3, "V", "R_y"),
        ("rot90(B3[2, -1, -1, 2, 2, 1, -2])", P2m3_v1, "D", "R_x"),
    ]
    for pn, Tt, tm, mut in cases:
        Tp = probes[pn]
        A = numerator_glue(Tp, Tt)
        B = numerator_glue(Tp, Tt.mutate(mut))
        A.simplify("global")
        B.simplify("global")
        hA, _ = P.hfk_laurent(A)
        hB, _ = P.hfk_laurent(B)
        diff = {q: hA.get(q, 0) - hB.get(q, 0) for q in set(hA) | set(hB) if hA.get(q, 0) != hB.get(q, 0)}
        vw = "D" if tm == "V" else "V"
        print(f"\n  {pn} x P(2,-3){'' if tm=='V' else '*v1'}[{tm}]  (v_w={vw}, mut={mut}):")
        if not diff:
            print("    D = 0  ==>  (g_1 - g_1bar) = 0  (i.e. g_1 = g_1bar in v_w={})".format(vw))
            continue
        by_d = {}
        for (a, dl), v in diff.items():
            by_d.setdefault(dl, {})[a] = v
        for dl in sorted(by_d):
            dp = poly_from_dict(by_d[dl])
            quo = sp.simplify(dp / denom)
            print(f"    delta={dl}: D_slice = {sp.factor(dp)}")
            print(f"              D_slice / ((t-t^-1)*V_t^2) = {sp.expand(quo)}   [factored: {sp.factor(quo)}]")
            # Check anti-symmetry under t -> t^-1 (must hold for g_1 - g_1bar!)
            assert sp.simplify(quo + quo.subs(t, 1 / t)) == 0, f"Not antisymmetric: {quo}"
        # Total over delta
        by_a = {}
        for (a, dl), v in diff.items():
            by_a[a] = by_a.get(a, 0) + v
        tot_p = poly_from_dict(by_a)
        tot_quo = sp.simplify(tot_p / denom)
        print(f"    TOTAL:    D_tot / ((t-t^-1)*V_t^2) = {sp.expand(tot_quo)}   [factored: {sp.factor(tot_quo)}]")
        assert sp.simplify(tot_quo + tot_quo.subs(t, 1 / t)) == 0


def main():
    check_p2m3_closures()
    check_g_minus_gbar()
    print("\nALL ASSERTIONS PASSED.")


if __name__ == "__main__":
    main()
