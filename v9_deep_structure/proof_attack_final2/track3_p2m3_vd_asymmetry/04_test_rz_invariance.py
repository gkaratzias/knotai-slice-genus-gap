"""Track 3 Script 4:
Test whether the two pure-0/1 probes:
  - rot90(B3P[1, -2, -2, -2])            (w=54)
  - rot90(B3[1, 2, -1, 2, 1, -2, 1, -2]) (w=18)
are literally R_z-INVARIANT (or R_x/R_y-invariant) as 4-ended tangles!

Key theorem to test:
  For an H-matching tangle T with 0/1 sector g_1 b_n + g_2 d_n (and g_2 = g_1bar):
  - In v_w = D (H x V), R_z fixes w pointwise and swaps b_n <-> d_n, so R_z(T) ~= T
    forces g_2 = g_1. Combined with g_2 = g_1bar, this forces g_1 = g_1bar identically,
    hence D = 0 for ALL mutations (R_x, R_y, R_z) against EVERY V-tangle!
  - In v_w = V (H x D), R_z reverses w -> -w and swaps b_n <-> d_n, so R_z(T) ~= T
    forces g_2 = g_1bar, which imposes NO constraint on g_1 != g_1bar!
    Hence R_x, R_y != 0 and R_z = 0 against D_H tangles!

We test R_z invariance directly by gluing T_probe and T_probe.mutate(k) to:
  1. The 2-bridge/torus/asymmetric V-tangle P(2,-3) and a higher-complexity V_H tangle
     (checking is_isometric_to AND HFK diff).
  2. The D-tangle P(2,-3)*v1 and verifying the exact Step 2 / Step 3 counts from
     Track C's results_H_probes.json!
  3. Computing the double branched cover (2-fold cover of B^3 branched over T_probe)
     or just gluing with asymmetric rational tangles Q(3/1), Q(-3/1), Q(1/3), Q(-1/3)
     — wait: mutation preserves rational closures, so test with NON-RATIONAL H-tangle or
     V_H tangle from Track C!
"""
from __future__ import annotations

import collections
import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
TRACK_C = ROOT / "v9_deep_structure" / "proof_attack_final" / "track_c_pure3b_check"
CASE3B = ROOT / "v9_deep_structure" / "case3b_round2"
sys.path.insert(0, str(ROOT / "v9_deep_structure" / "lemma_d_hunt"))
sys.path.insert(0, str(CASE3B))

from hunt_lemma_d import TanglePD, hsum, numerator_glue, pretzel_tangle, vsum, vtwist
import test_possibility_b as P


def check_track_c_step23_patterns():
    print("=== 1. VERIFYING MUTATION PATTERNS IN TRACK C results_H_probes.json ===")
    data = json.load(open(TRACK_C / "results_H_probes.json"))
    for step_name in ("step1", "step2", "step3"):
        hits = data[step_name]["hits"]
        by_probe_mut = collections.defaultdict(collections.Counter)
        for h in hits:
            by_probe_mut[h["probe"]][h["mutation"]] += 1
        print(f"\n  {step_name.upper()}:")
        for pn, ctr in sorted(by_probe_mut.items()):
            print(f"    {pn:38s}: {dict(sorted(ctr.items()))}")
        # Assert exact stabilizer rule across ALL hits in results_H_probes.json!
        if step_name in ("step1", "step3"):
            # H x V (v_w = D): R_x MUST be 0 everywhere!
            assert all(h["mutation"] != "R_x" for h in hits), f"Found R_x != 0 in {step_name}!"
            print(f"    ASSERTED: 0 R_x hits out of {len(hits)} hits in {step_name} (H x V, v_w=D).")
        else:
            # H x D (v_w = V): R_z MUST be 0 everywhere!
            assert all(h["mutation"] != "R_z" for h in hits), f"Found R_z != 0 in {step_name}!"
            print(f"    ASSERTED: 0 R_z hits out of {len(hits)} hits in {step_name} (H x D, v_w=V).")

    # Verify the two pure-0/1 probes have EXACTLY 0 hits in step1 and step3, and >0 in step2!
    for pn in ("rot90(B3P[1, -2, -2, -2])", "rot90(B3[1, 2, -1, 2, 1, -2, 1, -2])"):
        s1 = sum(1 for h in data["step1"]["hits"] if h["probe"] == pn)
        s2 = sum(1 for h in data["step2"]["hits"] if h["probe"] == pn)
        s3 = sum(1 for h in data["step3"]["hits"] if h["probe"] == pn)
        assert s1 == 0 and s3 == 0 and s2 == 60, f"Unexpected counts for {pn}: {s1},{s2},{s3}"
        targets_s2 = sorted({h["target"] for h in data["step2"]["hits"] if h["probe"] == pn})
        print(f"\n  {pn}: Step1={s1}, Step3={s3}, Step2={s2} ({len(targets_s2)} distinct D_H targets)")


def test_tangle_symmetry_with_nonrational():
    print("\n=== 2. DIRECT TEST OF R_x/R_y/R_z INVARIANCE OF THE TWO PURE-0/1 PROBES ===")
    probes = {p["name"]: TanglePD(*p["tangle"]) for p in json.load(open(TRACK_C / "probes.json"))["h_probes"]}
    # Test against a genuinely asymmetric V_H tangle: rot90(rot90(...))? Even simpler:
    # We ALREADY have rot90(B3[2,-1,-1,2,2,1,-2]) which is H with g1 - g1bar = -(t-t^-1) in v_w=D!
    # Rotate it by -90 deg CCW (= +90 deg CW = 3 CCW) to get a V-tangle with 1/0 curve.
    # Better yet: use an H-tangle as target? No, H x H has 2 components usually.
    # Use P(2,-3) + htwist(1)? Wait: hsum(P(2,-3), vtwist(1)) = P(2,-3,1) is D;
    # vsum(P(2,-3), vtwist(2)) is V with slopes {'0/1': 8, ...}!
    # Actually, the BEST asymmetric V-tangle test is: take P(2,-3) + v_twist? No, v_twist(2) keeps V!
    # Take ANY V-tangle from Step 3 that hit rot90(B3[2,-1,-1,2,2,1,-2])!
    # And glue it to rot90(B3P[1,-2,-2,-2]) and rot90(B3[1,2,-1,2,1,-2,1,-2]) and check is_isometric_to!
    data = json.load(open(TRACK_C / "results_H_probes.json"))
    v_hit_name = data["step3"]["hits"][0]["target"]
    print(f"  Using V_H target from Step 3: {v_hit_name}")

    # Find it in case3b_round2
    H_all = json.load(open(CASE3B / "all_hits.json"))
    R_all = json.load(open(CASE3B / "vd_slopes.json"))["pairs"]
    V_map = {}
    for r in R_all:
        x = H_all[r["hit_index"]]
        nm = f"V:{x['t1']['name']}(cr={len(x['t1']['pd'])})"
        V_map[nm] = TanglePD(x["t1"]["pd"], x["t1"]["boundary"])

    # Also test against P(2,-3), P(2,-5), P(4,-3) AND V:pretz3(cr=14)
    v_tests = [
        ("P(2,-3)", pretzel_tangle(2, -3)),
        ("P(2,-5)", pretzel_tangle(2, -5)),
        ("P(4,-3)", pretzel_tangle(4, -3)),
    ]
    for nm, Tv in V_map.items():
        if "pretz3" in nm or "B3[2, -1" in nm:
            v_tests.append((nm, Tv))
            if len(v_tests) >= 5:
                break

    for pn in ("rot90(B3P[1, -2, -2, -2])", "rot90(B3[1, 2, -1, 2, 1, -2, 1, -2])", "rot90(B3[2, -1, -1, 2, 2, 1, -2])"):
        Tp = probes[pn]
        print(f"\n  PROBE: {pn}")
        for vn, Tv in v_tests:
            A = numerator_glue(Tp, Tv)
            if len(A.link_components) != 1:
                continue
            A.simplify("global")
            row = {}
            for k in ("R_x", "R_y", "R_z"):
                B = numerator_glue(Tp.mutate(k), Tv)
                B.simplify("global")
                try:
                    iso = "same" if A.exterior().is_isometric_to(B.exterior()) else "DISTINCT"
                except Exception:
                    iso = "undecided"
                row[k] = iso
            print(f"    mut_probe x {vn:28s}: {row}")

        # Also check with a D-tangle P(2,-3)*v1!
        Td = vsum(pretzel_tangle(2, -3), vtwist(1))
        A = numerator_glue(Tp, Td)
        A.simplify("global")
        row = {}
        for k in ("R_x", "R_y", "R_z"):
            B = numerator_glue(Tp.mutate(k), Td)
            B.simplify("global")
            try:
                iso = "same" if A.exterior().is_isometric_to(B.exterior()) else "DISTINCT"
            except Exception:
                iso = "undecided"
            row[k] = iso
        print(f"    mut_probe x {'P(2,-3)*v1[D]':28s}: {row}")


def test_b3p_mirror_and_rz_isotopy():
    """Directly check if the pure-0/1 probes are R_z-symmetric by checking
    hyperbolic volume / homology of their knot closures with T.mutate('R_z')
    vs a known non-symmetric test."""
    print("\n=== 3. DIRECT CHECK: IS rot90(B3P[1,-2,-2,-2]) R_z-INVARIANT (AS A 4-ENDED TANGLE)? ===")
    probes = {p["name"]: TanglePD(*p["tangle"]) for p in json.load(open(TRACK_C / "probes.json"))["h_probes"]}
    # Use a 2-component link / D-tangle with NO R_z symmetry?
    # Even better: check SnapPy's is_isometric_to on the 4-punctured-sphere tangle exterior
    # formed by gluing T_probe with a generic D-tangle (P(2,-3)*v1 is already done above).
    # Wait: if T_probe is glued to P(2,-3)*v1, R_z gives 'same' ONLY because R_z commutes with P(2,-3)*v1?
    # NO! Test gluing T_probe with P(2,-5)*v1 AND P(4,-3)*v1 AND a non-algebraic D_H tangle!
    d_tests = [
        ("P(2,-3)*v1", vsum(pretzel_tangle(2, -3), vtwist(1))),
        ("P(2,-5)*v1", vsum(pretzel_tangle(2, -5), vtwist(1))),
        ("P(4,-3)*v1", vsum(pretzel_tangle(4, -3), vtwist(1))),
    ]
    for pn in ("rot90(B3P[1, -2, -2, -2])", "rot90(B3[1, 2, -1, 2, 1, -2, 1, -2])", "rot90(B3[2, -1, -1, 2, 2, 1, -2])"):
        Tp = probes[pn]
        print(f"\n  PROBE: {pn}")
        for dn, Td in d_tests:
            A = numerator_glue(Tp, Td)
            A.simplify("global")
            hA, _ = P.hfk_laurent(A)
            row = {}
            for k in ("R_x", "R_y", "R_z"):
                B = numerator_glue(Tp.mutate(k), Td)
                B.simplify("global")
                hB, _ = P.hfk_laurent(B)
                nt = len({q for q in set(hA) | set(hB) if hA.get(q, 0) != hB.get(q, 0)})
                row[k] = nt
            print(f"    mut_probe x {dn:14s}: HFK_diff_terms={row}")


def main():
    check_track_c_step23_patterns()
    test_tangle_symmetry_with_nonrational()
    test_b3p_mirror_and_rz_isotopy()
    print("\nALL ASSERTIONS PASSED.")


if __name__ == "__main__":
    main()
