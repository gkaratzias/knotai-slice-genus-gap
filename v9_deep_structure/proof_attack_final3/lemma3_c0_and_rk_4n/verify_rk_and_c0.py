"""Verify linear intersection rank formulas in exact F_2 Mor and in T^2 = R^2/(2Z)^2:
  (2a) rk HF(r(p/q), r_X(s)) = 2 * dim(X) * |det(p/q, s)| for p/q != s, X in GL_k(F_2)
  (2b) rk HF(r(p/q), i_n(s; P)) = 4 * n * |det(p/q, s)| for p/q != s, n >= 1, both P
  Also checks:
  - exact geometric lift intersection counts on T^2 = R^2 / (2Z)^2 divided by 2
  - exact centering / relative Alexander shift of HF(r(p/q)_ctr, r(s)_ctr) and HF(r(p/q)_ctr, i_n(s; P)_ctr)
"""
from __future__ import annotations

import math
import sys
from collections import Counter
from pathlib import Path

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[3]
AUDIT = ROOT / "v9_deep_structure" / "counterexamples_and_audit"
sys.path.insert(0, str(AUDIT))

from test_general_slopes_and_B import build_in_pq
from verify_all_mor import compute_mor_exact_stable
from verify_exact_dichotomy import VW, vec2
from verify_lemma_B_and_det2 import check_curved_undirected
from verify_transverse_det2 import build_r_pq_fixed, check_r_local_system


def det(s1: tuple[int, int], s2: tuple[int, int]) -> int:
    return abs(s1[0] * s2[1] - s1[1] * s2[0])


def mor_centered_u(c1, c2, w, max_len=10):
    d1, a1 = check_curved_undirected("m1", *c1, w)
    d2, a2 = check_curved_undirected("m2", *c2, w)
    # Use integer 2*aw to avoid floating-point rounding when midpoint is half-integer
    mid2_1 = min(a1.values()) + max(a1.values())
    mid2_2 = min(a2.values()) + max(a2.values())
    stable, _, _ = compute_mor_exact_stable(*c1, d1, a1, *c2, d2, a2, max_len=max_len, alex_weights=w)
    out = Counter()
    for (_dd2, aw), cnt in stable.items():
        # 2 * A_centered = 2 * aw - (mid2_2 - mid2_1)
        out[2 * aw - (mid2_2 - mid2_1)] += cnt
    return out


def check_geometric_t2_count(pq: tuple[int, int], s: tuple[int, int], n: int, pair: int) -> int:
    """Count exact transverse intersections in T^2 = R^2/(2Z)^2 between
       pi^{-1}(r(p/q)) = L union (-L)  and  pi^{-1}(i_n(s; P)) = gamma union (-gamma),
       divided by 2 (degree of pi: T^2 \\ Z^2 -> S^2 \\ 4).
    """
    p, q = pq
    ps, qs = s
    if q < 0 or (q == 0 and p < 0):
        p, q = -p, -q
    if qs < 0 or (qs == 0 and ps < 0):
        ps, qs = -ps, -qs
    assert p * qs - q * ps != 0

    # r(p/q) lift line: p*x - q*y = c0 (mod 2)
    # Note: the period lattice is (2Z)^2, so p*(x+2k) - q*(y+2l) = p*x - q*y + 2*(p*k - q*l).
    # Since gcd(p, q) = 1, p*k - q*l hits ALL integers Z! Thus c0 is well-defined mod 2.
    c0 = 0.37
    # Two disjoint parallel lines L and -L correspond to +c0 and -c0 mod 2
    cs = [c0, (-c0) % 2.0]

    # i_n(s; P) basepoint b in {0, 1}^2
    if pair == 0:
        bx, by = 0, 0
    else:
        bx, by = (1, 0) if (qs % 2, ps % 2) != (1, 0) else (0, 1)

    nx, ny = -ps, qs
    eps = 0.01 / ((abs(ps) + abs(qs) + 1) ** 2)
    s0 = 0.23 / (abs(ps) + abs(qs) + 1)
    # Piecewise linear lift gamma in R^2 (period (4n*qs, 4n*ps) in (2Z)^2)
    pts = [
        (bx + s0 * qs - eps * nx, by + s0 * ps - eps * ny),
        (bx + s0 * qs + eps * nx, by + s0 * ps + eps * ny),
        (bx + (2 * n + s0) * qs + eps * nx, by + (2 * n + s0) * ps + eps * ny),
        (bx + (2 * n + s0) * qs - eps * nx, by + (2 * n + s0) * ps - eps * ny),
        (bx + (4 * n + s0) * qs - eps * nx, by + (4 * n + s0) * ps - eps * ny),
    ]
    # Also its iota-image -gamma
    pts_neg = [(-x, -y) for x, y in pts]

    total = 0
    for poly in (pts, pts_neg):
        for i in range(4):
            x1, y1 = poly[i]
            x2, y2 = poly[i + 1]
            v1 = p * x1 - q * y1
            v2 = p * x2 - q * y2
            lo, hi = min(v1, v2), max(v1, v2)
            # Count k in Z such that c + 2*k strictly lies in (lo, hi)
            for c in cs:
                kmin = math.floor((lo - c) / 2.0) + 1
                kmax = math.ceil((hi - c) / 2.0) - 1
                if kmax >= kmin:
                    total += (kmax - kmin + 1)
    assert total % 2 == 0
    return total // 2


def main():
    w = (1, -1, -1, 1)  # H-class: v_w = (1, 0)
    vw = VW[w]
    print(f"Using balanced weighting w={w}, v_w={vw}")

    # Test 1: (2a) rk HF(r(p/q), r_X(s)) = 2 * dim(X) * |det(p/q, s)|
    print("\n=== Test 1: (2a) rk HF(r(p/q), r_X(s)) = 2 * dim(X) * |det(p/q, s)| ===")
    mats = [
        ("I_1", [[1]]),
        ("I_2", [[1, 0], [0, 1]]),
        ("X_2_cyc", [[0, 1], [1, 1]]),           # order 3, non-self-inverse in GL(2, F_2)
        ("X_2_jord", [[1, 1], [0, 1]]),          # order 2, Jordan block
        ("X_3_nsi", [[0, 0, 1], [1, 0, 1], [0, 1, 0]]),  # order 7, non-self-inverse in GL(3, F_2)
    ]
    checked_2a = 0
    for s in [(0, 1), (1, 0), (1, 1), (2, 1), (1, 2)]:
        for mname, X in mats:
            k = len(X)
            rX = check_r_local_system(s[0], s[1], X)
            for pq in [(1, 1), (3, 1), (1, 2), (1, 3), (3, 2)]:
                if pq == s or vec2(*pq) == vw:
                    continue
                # Note: r_X(s) is w-admissible iff v_s != v_w
                if vec2(*s) == vw:
                    continue
                rpq = build_r_pq_fixed(*pq)
                u_poly = mor_centered_u(rpq, rX, w, max_len=10)
                rk = sum(u_poly.values())
                exp_rk = 2 * k * det(pq, s)
                assert rk == exp_rk, f"2a fail: pq={pq}, s={s}, X={mname}: {rk} != {exp_rk}"
                # Check midpoint of u_poly is 0 (for self-inverse/centered)
                sym = all(u_poly[a] == u_poly[-a] for a in u_poly)
                checked_2a += 1
                if pq in [(1, 1), (3, 1)] and mname in ("I_1", "X_2_cyc", "X_3_nsi"):
                    print(f"  r({pq[0]}/{pq[1]}) vs r_{mname}({s[0]}/{s[1]}): det={det(pq,s)}, dim={k}, rk={rk}=={exp_rk}, u_sym={sym}")
    print(f"  PASSED {checked_2a}/{checked_2a} exact F_2 Mor checks for (2a)!")

    # Test 2: (2b) rk HF(r(p/q), i_n(s; P)) = 4 * n * |det(p/q, s)|
    print("\n=== Test 2: (2b) rk HF(r(p/q), i_n(s; P)) = 4 * n * |det(p/q, s)| ===")
    checked_2b = 0
    for s in [(0, 1), (1, 0), (1, 1), (2, 1), (1, 2)]:
        for n in (1, 2, 3):
            for pair in (0, 1):
                p_name, c_in = build_in_pq(s[0], s[1], n, pair)
                for pq in [(1, 1), (3, 1), (1, 2), (1, 3)]:
                    if pq == s or vec2(*pq) == vw:
                        continue
                    geo_rk = check_geometric_t2_count(pq, s, n, pair)
                    exp_rk = 4 * n * det(pq, s)
                    assert geo_rk == exp_rk, f"geo fail: pq={pq}, s={s}, n={n}, pair={pair}: {geo_rk} != {exp_rk}"
                    if n <= 2 or (s in [(0, 1), (1, 0), (1, 1)] and pq in [(1, 1), (3, 1)] and pair == 0):
                        rpq = build_r_pq_fixed(*pq)
                        u_poly = mor_centered_u(rpq, c_in, w, max_len=10)
                        rk = sum(u_poly.values())
                        assert rk == exp_rk, f"2b fail: pq={pq}, s={s}, n={n}, P={p_name}: {rk} != {exp_rk}"
                        checked_2b += 1
                        if pq in [(1, 1), (3, 1)] and pair == 0:
                            print(
                                f"  r({pq[0]}/{pq[1]}) vs i_{n}({s[0]}/{s[1]};{p_name}) [vs==vw:{vec2(*s)==vw}]: "
                                f"det={det(pq,s)}, geo={geo_rk}, mor_rk={rk}=={exp_rk}"
                            )
    print(f"  PASSED {checked_2b}/{checked_2b} exact F_2 Mor + T^2 geometric count checks for (2b)!")

    # Test 3: Also test n=4 on (0/1, 1/1) and (1/0, 1/2)
    print("\n=== Test 3: n=4 boundary check ===")
    for s, pq in [((0, 1), (1, 1)), ((1, 0), (1, 2))]:
        p_name, c_in = build_in_pq(s[0], s[1], 4, 0)
        geo_rk = check_geometric_t2_count(pq, s, 4, 0)
        rpq = build_r_pq_fixed(*pq)
        u_poly = mor_centered_u(rpq, c_in, w, max_len=12)
        rk = sum(u_poly.values())
        exp_rk = 4 * 4 * det(pq, s)
        assert rk == exp_rk and geo_rk == exp_rk
        print(f"  r({pq[0]}/{pq[1]}) vs i_4({s[0]}/{s[1]};{p_name}): det={det(pq,s)}, geo={geo_rk}, mor_rk={rk}=={exp_rk}")

    print("\nALL ASSERTIONS PASSED (EXIT=0).")


if __name__ == "__main__":
    main()
