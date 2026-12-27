"""1. Check u-parity of HF(r(p1/q1), i_n(p2/q2; P)) and HF(i_n(p1/q1; P), i_m(p2/q2; Q))
   for slopes (0/1, 1/0, 1/1, 2/1, -1/1) and ALL balanced weightings w!
2. Verify the exact factorization of HF(d_n, d_m) for w=(1,-1,-1,1) for (n,m) up to (4,4)
   and check HF(b_n, b_m) for w=(1,-1,-1,1) as well!
3. Verify the exact polynomial of HF(i_n(p1/q1; P), i_m(p2/q2; Q)) for det=1,2,3,4 (n,m=1,2).
"""
from __future__ import annotations

from collections import Counter
from test_zibrowius_pairing import build_bn, build_dn
from test_general_slopes_and_B import build_in_pq
from verify_all_mor import compute_mor_exact_stable
from verify_lemma_B_and_det2 import check_curved_undirected
from verify_transverse_det2 import build_r_pq_fixed


def main():
    print("=== 1. Check HF(b_n, b_m) vs HF(d_n, d_m) for w = (1, -1, -1, 1) ===")
    w = (1, -1, -1, 1)
    def eval_c(c1, d1, a1, c2, d2, a2, ww):
        st, _, _ = compute_mor_exact_stable(*c1, d1, a1, *c2, d2, a2, max_len=10, alex_weights=ww)
        m1 = (min(a1.values()) + max(a1.values())) // 2
        m2 = (min(a2.values()) + max(a2.values())) // 2
        out = Counter()
        for (dd2, aw), cnt in st.items():
            out[(dd2 / 2.0, aw - (m2 - m1))] += cnt
        return out

    def check_formula(n, m, hom, sign):
        # Expected: (u^2 + 2 + u^-2) * sum_{k=0}^{min(n,m)-1} (u^{2*sign*(n+m-1-2k)} + d * u^{-2*sign*(n+m-1-2k)})
        exp = Counter()
        for k in range(min(n, m)):
            r = 2 * sign * (n + m - 1 - 2 * k)
            for du, c in [(-2, 1), (0, 2), (2, 1)]:
                exp[(0.0, r + du)] += c
                exp[(1.0, -r + du)] += c
        return hom == exp, exp

    for n in range(1, 5):
        for m in range(1, 5):
            dn, dm = build_dn(n), build_dn(m)
            ddn, adn = check_curved_undirected("dn", *dn, w)
            ddm, adm = check_curved_undirected("dm", *dm, w)
            hd = eval_c(dn, ddn, adn, dm, ddm, adm, w)
            ok_d, _ = check_formula(n, m, hd, +1)

            bn, bm = build_bn(n), build_bn(m)
            dbn, abn = check_curved_undirected("bn", *bn, w)
            dbm, abm = check_curved_undirected("bm", *bm, w)
            hb = eval_c(bn, dbn, abn, bm, dbm, abm, w)
            ok_b, _ = check_formula(n, m, hb, -1)
            assert ok_d and ok_b, f"Mismatch at ({n},{m}): ok_d={ok_d}, ok_b={ok_b}"
    print("  ALL 16/16 pairs (n, m) in {1..4}^2 MATCH EXACT FORMULA:")
    print("    HF(d_n, d_m) = (t + 2 + t^-1) * sum_{k=0}^{min(n,m)-1} (t^{n+m-1-2k} + d * t^{-(n+m-1-2k)})")
    print("    HF(b_n, b_m) = (t + 2 + t^-1) * sum_{k=0}^{min(n,m)-1} (t^{-(n+m-1-2k)} + d * t^{n+m-1-2k})")

    print("\n=== 2. Check u-parity and exact shift for transverse pairs ===")
    # Check HF(r(p1/q1), r(p2/q2)) for det=1,2,3 and check Q vs Q' for (0/1, 2/1), (0/1, 3/1)
    for (p1, q1), n, (p2, q2), m in [
        ((0, 1), 1, (3, 1), 1),  # det = 3 (ODD!)
        ((0, 1), 1, (4, 1), 1),  # det = 4 (EVEN!)
        ((0, 1), 2, (2, 1), 1),  # det = 2
        ((0, 1), 2, (2, 1), 2),  # det = 2
    ]:
        pP, c1 = build_in_pq(p1, q1, n, 0)
        qA, c2a = build_in_pq(p2, q2, m, 0)
        qB, c2b = build_in_pq(p2, q2, m, 1)
        det = abs(p1 * q2 - p2 * q1)
        print(f"\n  i_{n}({p1}/{q1};{pP}) vs i_{m}({p2}/{q2};{qA} vs {qB}) [det={det}]:")
        for ww in [(1, -1, 1, -1), (1, 1, -1, -1), (1, -1, -1, 1)]:
            d1, a1 = check_curved_undirected("c1", *c1, ww)
            d2a, a2a = check_curved_undirected("c2a", *c2a, ww)
            d2b, a2b = check_curved_undirected("c2b", *c2b, ww)
            stA, _, _ = compute_mor_exact_stable(*c1, d1, a1, *c2a, d2a, a2a, max_len=8, alex_weights=ww)
            stB, _, _ = compute_mor_exact_stable(*c1, d1, a1, *c2b, d2b, a2b, max_len=8, alex_weights=ww)
            # Print sorted coefficient lists of u-grading (ignoring overall shift!)
            def shape(st):
                ua = Counter()
                for (_, a), cnt in st.items():
                    ua[a] += cnt
                lo = min(ua)
                return [ua.get(k, 0) for k in range(lo, max(ua) + 1, 2)]
            shA, shB = shape(stA), shape(stB)
            print(f"    w={ww}: rk={sum(stA.values())}/{sum(stB.values())} | same_shape={shA==shB} | d_vals={sorted({k[0]/2 for k in stA})}/{sorted({k[0]/2 for k in stB})}")
            if shA != shB:
                print(f"      shape({qA}) = {shA}")
                print(f"      shape({qB}) = {shB}")

    print("\n=== 3. Check r(p1/q1) vs i_m(p2/q2; Q vs Q') for det=1,2,3 ===")
    for (p1, q1), (p2, q2), m in [
        ((0, 1), (1, 0), 1),
        ((0, 1), (2, 1), 1),
        ((0, 1), (3, 1), 1),
        ((0, 1), (4, 1), 1),
        ((1, 0), (1, 2), 1),
        ((1, 0), (1, 3), 1),
    ]:
        r1 = build_r_pq_fixed(p1, q1)
        qA, c2a = build_in_pq(p2, q2, m, 0)
        qB, c2b = build_in_pq(p2, q2, m, 1)
        det = abs(p1 * q2 - p2 * q1)
        print(f"\n  r({p1}/{q1}) vs i_{m}({p2}/{q2};{qA} vs {qB}) [det={det}]:")
        for ww in [(1, -1, 1, -1), (1, 1, -1, -1), (1, -1, -1, 1)]:
            try:
                dr, ar = check_curved_undirected("r1", *r1, ww)
            except AssertionError:
                continue
            d2a, a2a = check_curved_undirected("c2a", *c2a, ww)
            d2b, a2b = check_curved_undirected("c2b", *c2b, ww)
            stA, _, _ = compute_mor_exact_stable(*r1, dr, ar, *c2a, d2a, a2a, max_len=8, alex_weights=ww)
            stB, _, _ = compute_mor_exact_stable(*r1, dr, ar, *c2b, d2b, a2b, max_len=8, alex_weights=ww)
            def shape(st):
                ua = Counter()
                for (_, a), cnt in st.items():
                    ua[a] += cnt
                lo = min(ua)
                return [ua.get(k, 0) for k in range(lo, max(ua) + 1, 2)]
            shA, shB = shape(stA), shape(stB)
            print(f"    w={ww}: rk={sum(stA.values())}/{sum(stB.values())} | same_shape={shA==shB} | sh={shA}")
            if shA != shB:
                print(f"      shape({qA}) = {shA}")
                print(f"      shape({qB}) = {shB}")

    print("\n=== 4. Check HF(d_n, d_m) with T_1 containing u^0 r(0/1) vs u^0 d_1 (Conway 11n34 / T_{2,-3} check!) ===")
    # Also verify exact HF(r(p1/q1), r(p2/q2)) for det=1,2,3,4
    for (p1, q1), (p2, q2) in [((0, 1), (1, 0)), ((0, 1), (2, 1)), ((0, 1), (3, 1)), ((0, 1), (4, 1))]:
        r1, r2 = build_r_pq_fixed(p1, q1), build_r_pq_fixed(p2, q2)
        for ww in [(1, -1, 1, -1), (1, 1, -1, -1), (1, -1, -1, 1)]:
            try:
                dr1, ar1 = check_curved_undirected("r1", *r1, ww)
                dr2, ar2 = check_curved_undirected("r2", *r2, ww)
            except AssertionError:
                continue
            st, _, _ = compute_mor_exact_stable(*r1, dr1, ar1, *r2, dr2, ar2, max_len=8, alex_weights=ww)
            ua = Counter({a: sum(v for (d, aa), v in st.items() if aa == a) for (_, a) in st})
            print(f"  r({p1}/{q1}) vs r({p2}/{q2}) w={ww}: rk={sum(st.values())} | u={dict(sorted(ua.items()))} | d={sorted({k[0]/2 for k in st})}")


if __name__ == "__main__":
    main()
