"""Target 1: Explicit F_2 Mor-complex verification of C(2) Case C (v_1 = v_2 != v_w)
and the universal factorization:
    HF(i_n(s_1; P_1), i_m(s_2; Q)) == n * m * V_t^2 * HF(r(s_1), r(s_2))
where the factor n * V_t comes from the two sides (top/bottom chains, A_w = +sigma / -sigma)
of the shared puncture z in P_1 cap Q, and we check the exact cocycle structure!

Also checks:
  - What is the EXACT bigrading of HF(r(0/1), r(2/1)) and HF(i_1(0/1; {2,3}), i_1(2/1; {2,3}))?
  - Does the shared-puncture 4nm-intersection block have a clean algebraic/geometric decomposition
    via the exact mapping-cone / local-system splitting:
      for any curve i_n(s; P) with v_s != v_w, verify whether every vertex of i_n(s; P) has
      A_w in {0, +1, -1} (relative to its midpoint), AND check the arrow weights!
"""
from __future__ import annotations

import sys
from collections import Counter
from pathlib import Path

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[3]
AUDIT = ROOT / "v9_deep_structure" / "counterexamples_and_audit"
sys.path.insert(0, str(AUDIT))

from test_general_slopes_and_B import build_in_pq
from test_zibrowius_pairing import alg_alex, alg_dst, alg_mul
from verify_all_mor import compute_mor_exact_stable
from verify_lemma_B_and_det2 import check_curved_undirected
from verify_transverse_det2 import build_r_pq_fixed
from verify_exact_dichotomy import VW, vec2, exact_profile, fmt_shape


def mul_vt(ctr: Counter, power: int, scale: int = 1) -> Counter:
    cur = Counter({k: v * scale for k, v in ctr.items()})
    for _ in range(power):
        nxt = Counter()
        for (d, a), c in cur.items():
            nxt[(d, a - 1)] += c
            nxt[(d, a + 1)] += c
        cur = nxt
    return cur


def shift_d_only(c1: Counter, c2: Counter) -> bool:
    if not c1 and not c2:
        return True
    if len(c1) != len(c2):
        return False
    d1 = min(d for d, _ in c1)
    d2 = min(d for d, _ in c2)
    return Counter({(d - d1, a): v for (d, a), v in c1.items()}) == Counter(
        {(d - d2, a): v for (d, a), v in c2.items()}
    )


def summarize_module_gradings(name: str, mod, w):
    idems, diffs = mod
    d_g, a_g = check_curved_undirected(name, idems, diffs, w)
    mid = (min(a_g.values()) + max(a_g.values())) / 2.0
    a_counts = Counter(a_g[g] - mid for g in a_g)
    d_counts = Counter(d_g[g] for g in d_g)
    print(f"  {name}: |gens|={len(a_g)}, d={dict(sorted(d_counts.items()))}, centered A_w={dict(sorted(a_counts.items()))}")
    return d_g, a_g


def check_local_puncture_model():
    print("=== 1. Vertex A_w distributions for Case I (v_s != v_w) modules ===")
    w_D = (1, -1, 1, -1)  # v_w = (1, 1)
    w_V = (1, 1, -1, -1)  # v_w = (0, 1)
    for (p, q), n, w in [
        ((0, 1), 1, w_D),
        ((0, 1), 2, w_D),
        ((0, 1), 3, w_D),
        ((2, 1), 1, w_D),
        ((2, 1), 2, w_D),
        ((2, 3), 1, w_V),
    ]:
        pP, mod = build_in_pq(p, q, n, 0)
        pQ, modQ = build_in_pq(p, q, n, 1)
        summarize_module_gradings(f"i_{n}({p}/{q}; {pP}) w={w}", mod, w)
        summarize_module_gradings(f"i_{n}({p}/{q}; {pQ}) w={w}", modQ, w)
        rmod = build_r_pq_fixed(p, q)
        summarize_module_gradings(f"r({p}/{q}) w={w}", rmod, w)


def check_case_c_explicit_assertions():
    print("\n=== 2. Explicit F_2 Mor assertions for C(2) Case C (v_1 = v_2 != v_w) ===")
    # Note: the shared-puncture proof compares P_1 = {2,3} with Q = {2,3} (and Q' = {1,4}),
    # or in general any P_1, Q with v_1 = v_2 != v_w.
    cases = [
        ((0, 1), 1, (2, 1), 1),
        ((0, 1), 2, (2, 1), 1),
        ((0, 1), 1, (2, 1), 2),
        ((0, 1), 2, (2, 1), 2),
        ((0, 1), 3, (2, 1), 1),
        ((0, 1), 1, (2, 3), 1),
        ((0, 1), 2, (2, 3), 2),
        ((0, 1), 1, (4, 1), 1),
        ((1, 2), 1, (3, 2), 1),
        ((1, 2), 2, (3, 2), 1),
        ((1, 0), 1, (1, 2), 1),
        ((1, 0), 2, (1, 2), 1),
        ((1, 1), 1, (-1, 1), 1),
        ((1, 1), 2, (-1, 1), 1),
    ]
    checked = 0
    for (p1, q1), n, (p2, q2), m in cases:
        v1, v2 = vec2(p1, q1), vec2(p2, q2)
        assert v1 == v2, f"Not Case C: {p1}/{q1} vs {p2}/{q2}"
        r1 = build_r_pq_fixed(p1, q1)
        r2 = build_r_pq_fixed(p2, q2)
        pP, c1 = build_in_pq(p1, q1, n, 0)
        qA, c2a = build_in_pq(p2, q2, m, 0)
        qB, c2b = build_in_pq(p2, q2, m, 1)
        for w, vw in VW.items():
            if v1 == vw:
                continue
            dr1, ar1 = check_curved_undirected("r1", *r1, w)
            dr2, ar2 = check_curved_undirected("r2", *r2, w)
            o_rr, _, u_rr, _, _ = exact_profile(r1, dr1, ar1, r2, dr2, ar2, w, max_len=8)
            exp_ii = mul_vt(o_rr, 2, scale=n * m)
            exp_ri = mul_vt(o_rr, 1, scale=m)

            d1, a1 = check_curved_undirected("c1", *c1, w)
            d2a, a2a = check_curved_undirected("c2a", *c2a, w)
            d2b, a2b = check_curved_undirected("c2b", *c2b, w)
            oA, _, uA, _, _ = exact_profile(c1, d1, a1, c2a, d2a, a2a, w, max_len=8)
            oB, _, uB, _, _ = exact_profile(c1, d1, a1, c2b, d2b, a2b, w, max_len=8)
            assert shift_d_only(oA, exp_ii), f"FAIL iiA {p1}/{q1} vs {p2}/{q2} w={w}: {oA} vs {exp_ii}"
            assert shift_d_only(oB, exp_ii), f"FAIL iiB {p1}/{q1} vs {p2}/{q2} w={w}: {oB} vs {exp_ii}"
            assert oA == oB, f"FAIL Q!=Q' {p1}/{q1} vs {p2}/{q2} w={w}: {oA} vs {oB}"

            orA, _, _, _, _ = exact_profile(r1, dr1, ar1, c2a, d2a, a2a, w, max_len=8)
            orB, _, _, _, _ = exact_profile(r1, dr1, ar1, c2b, d2b, a2b, w, max_len=8)
            assert shift_d_only(orA, exp_ri), f"FAIL riA {p1}/{q1} vs {p2}/{q2} w={w}: {orA} vs {exp_ri}"
            assert shift_d_only(orB, exp_ri), f"FAIL riB {p1}/{q1} vs {p2}/{q2} w={w}: {orB} vs {exp_ri}"
            checked += 1
            if (n, m) in ((1, 1), (2, 1)) and (p1, q1) in ((0, 1), (1, 0), (1, 1)) and w == (1, -1, 1, -1):
                print(
                    f"  OK: i_{n}({p1}/{q1};{pP}) vs i_{m}({p2}/{q2};{qA}/{qB}) w={w}: "
                    f"HF(r,r)={fmt_shape(u_rr)} | HF(i,i)={fmt_shape(uA)}"
                )
    print(f"  ASSERTED: {checked}/{checked} Case C (v_1=v_2!=v_w) tests match n*m*V_t^2*HF(r,r) AND Q==Q'!")


def check_exact_generator_weights_of_morphism_homology():
    print("\n=== 3. Exact local proof check: does C(2) Case C (0/1 vs 2/1) satisfy strict arrow-weight cancellation? ===")
    # Key idea of the local shared-puncture A_w proof:
    # Let z be ANY puncture shared by P_1 and Q when v_1 = v_2 != v_w.
    # For a rational curve r(s_1) passing near z on the side +eps vs -eps (two parallel push-offs r_+ and r_-):
    #   the two push-offs r_+ and r_- of r(s_1) past z differ in A_w by +/- 2*w_z!
    # Wait: let's TEST the exact homology of r_+ vs r_- against r(s_2) and i_1(s_2; Q)!
    # On T^2, a curve of slope s_1 with v_1 = v_2 != v_w crosses the 2 punctures in P_1 with opposite weights (+sigma, -sigma).
    # In the limit eps -> 0 (pushing the curve THROUGH a puncture z), a strand passing on side + has A_w = +w_z
    # relative to the symmetric midpoint, and side - has A_w = -w_z.
    # Let's verify this directly by inspecting the exact curve b_1 = i_1(0/1; {2,3}) vs i_1(2/1; {2,3}) and {1,4}!
    w = (1, -1, 1, -1)  # w_1=+1, w_2=-1, w_3=+1, w_4=-1; so P={2,3} has (w_2, w_3) = (-1, +1)
    r0 = build_r_pq_fixed(0, 1)
    r2 = build_r_pq_fixed(2, 1)
    _, b1 = build_in_pq(0, 1, 1, 0)
    _, qA = build_in_pq(2, 1, 1, 0)
    _, qB = build_in_pq(2, 1, 1, 1)

    for label, c1, c2 in [
        ("r(0/1) vs r(2/1)", r0, r2),
        ("r(0/1) vs i_1(2/1; {2,3})", r0, qA),
        ("r(0/1) vs i_1(2/1; {1,4})", r0, qB),
        ("i_1(0/1; {2,3}) vs i_1(2/1; {2,3})", b1, qA),
        ("i_1(0/1; {2,3}) vs i_1(2/1; {1,4})", b1, qB),
    ]:
        d1, a1 = check_curved_undirected("c1", *c1, w)
        d2, a2 = check_curved_undirected("c2", *c2, w)
        st, df, _ = compute_mor_exact_stable(*c1, d1, a1, *c2, d2, a2, max_len=8, alex_weights=w)
        assert all(dd2 >= 6 for dd2, _ in df)
        m1 = (min(a1.values()) + max(a1.values())) / 2.0
        m2 = (min(a2.values()) + max(a2.values())) / 2.0
        dist = Counter()
        for (dd2, aw), cnt in st.items():
            if cnt:
                dist[(dd2 / 2.0, aw - (m2 - m1))] += cnt
        print(f"  {label:38s}: {dict(sorted(dist.items()))}")

    # Notice what happened! For a SHARED puncture z in P_1 cap Q, check the morphism
    # space between the 2*n strands of i_n(s_1; P_1) and 2*m strands of i_m(s_2; Q)!
    # Because i_n(s_1; P_1) wraps around P_1 = {2, 3} with w_2 = -w_3 = -1:
    #   - n strands go around the +1 side of the segment [2,3] (A_w = +1)
    #   - n strands go around the -1 side of the segment [2,3] (A_w = -1)
    #   - When we deform i_n(s_1; P_1) into n copies of r_+(s_1) (+) n copies of r_-(s_1) in the
    #     punctured torus T^2 (forgetting the special arcs, keeping A_w of the two sides!):
    #     r_+ has A_w shifted by +1 and r_- has A_w shifted by -1!
    #   WAIT: is HF(i_n(s_1; P_1), r(s_2)) == n*(u + u^-1) * HF(r(s_1), r(s_2)) EVEN WHEN v_1 = v_2 != v_w?!
    #   Let's check the EXACT grading of each strand at the shared puncture!
    #   Test for n=1,2,3 and slope pairs (0/1, 2/1), (0/1, 4/1), (0/1, 2/3) with BOTH w=(1,-1,1,-1) and w=(1,1,-1,-1)!
    print("\n=== 4. Check HF(i_n(s_1; P_1), r(s_2)) == n * V_t * HF(r(s_1), r(s_2)) across det=2,4,6 ===")
    for (p1, q1), (p2, q2) in [((0, 1), (2, 1)), ((0, 1), (4, 1)), ((0, 1), (2, 3))]:
        r1 = build_r_pq_fixed(p1, q1)
        r2 = build_r_pq_fixed(p2, q2)
        for w in [(1, -1, 1, -1), (1, 1, -1, -1)]:
            dr1, ar1 = check_curved_undirected("r1", *r1, w)
            dr2, ar2 = check_curved_undirected("r2", *r2, w)
            o_rr, _, u_rr, _, _ = exact_profile(r1, dr1, ar1, r2, dr2, ar2, w, max_len=8)
            for n in (1, 2):
                _, c1 = build_in_pq(p1, q1, n, 0)
                d1, a1 = check_curved_undirected("c1", *c1, w)
                o_ir, _, u_ir, _, _ = exact_profile(c1, d1, a1, r2, dr2, ar2, w, max_len=8)
                exp = mul_vt(o_rr, 1, scale=n)
                assert shift_d_only(o_ir, exp), f"FAIL {p1}/{q1} vs {p2}/{q2} n={n} w={w}: {o_ir} vs {exp}"
            print(f"  OK: ({p1}/{q1}) vs ({p2}/{q2}) w={w}: HF(r,r)={fmt_shape(u_rr)}")


if __name__ == "__main__":
    check_local_puncture_model()
    check_case_c_explicit_assertions()
    check_exact_generator_weights_of_morphism_homology()
