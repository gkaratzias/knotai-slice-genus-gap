"""Verify the exact algebraic check D(f) = 0 for the 8 families of m cocycles
in Mor(b_n, b_m) (for n >= m >= 1) and verify the exact (d, u) grading of each family
in both Case I (w=(1,1,-1,-1)) and Case II (w=(1,-1,-1,1)) for ALL 1 <= m <= n <= 4!
"""
from __future__ import annotations

from collections import Counter, defaultdict
from test_zibrowius_pairing import alg_alex, alg_dst, alg_elem, alg_mul, build_bn
from verify_lemma_B_and_det2 import check_curved_undirected


def bn_idx(n: int, kind: str, k: int = 0) -> int:
    if kind == "b0":
        return 0
    if kind == "b1":
        return 2 * n + 1
    if kind == "c":
        if 1 <= k <= n:
            return 2 * k - 1
        assert n + 1 <= k <= 2 * n
        return 2 * n + 2 + 2 * (k - n - 1)
    if kind == "a":
        if 1 <= k <= n:
            return 2 * k
        assert n + 1 <= k <= 2 * n
        return 2 * n + 3 + 2 * (k - n - 1)
    raise ValueError(kind)


def check_cocycle(name, c1, c2, terms):
    """Verify D(sum terms) == 0 in Mor(c1, c2) mod 2! Each term is (x, y, el)."""
    idems1, arrows1 = c1
    idems2, arrows2 = c2
    in1 = defaultdict(list)
    for u, v, el in arrows1:
        in1[v].append((u, el))
    out2 = defaultdict(list)
    for u, v, el in arrows2:
        out2[u].append((v, el))
    d_out = Counter()
    for x, y, el in terms:
        assert el[0] == idems1[x] and alg_dst(el) == idems2[y], f"{name}: bad idems on {(x,y,el)}"
        for z, beta in out2[y]:
            prod = alg_mul(el, beta)
            if prod is not None:
                d_out[(x, z, prod)] ^= 1
        for w, alpha in in1[x]:
            prod = alg_mul(alpha, el)
            if prod is not None:
                d_out[(w, y, prod)] ^= 1
    nz = {k for k, v in d_out.items() if v}
    assert not nz, f"{name}: D != 0! leftover={nz}"


def grading_of_term(term, d1, a1, d2, a2, w):
    x, y, el = term
    ea = alg_alex(el)
    dd2 = d2[y] - d1[x] + el[2]
    aw = a2[y] - a1[x] + sum(ea[i] * w[i] for i in range(4))
    return (dd2 / 2.0, aw)


def build_8m_cocycles(n: int, m: int):
    """Returns 8*m explicit cocycles in Mor(b_n, b_m) for ANY n >= m >= 1!
    Every single one is either 2-term, 3-term, or a short chain of identity arrows!
    """
    assert n >= m >= 1
    # Algebra element helpers (a=0, b=1, c=2, d=3)
    e_a = alg_elem(0, "e", 0)
    e_b = alg_elem(1, "e", 0)
    e_c = alg_elem(2, "e", 0)
    p2 = alg_elem(0, "p", 1)     # a -> b
    p3 = alg_elem(1, "p", 1)     # b -> c
    p41 = alg_elem(2, "p", 2)    # c -> a
    p412 = alg_elem(2, "p", 3)   # c -> b
    q2 = alg_elem(1, "q", 1)     # b -> a
    q3 = alg_elem(2, "q", 1)     # c -> b
    q14 = alg_elem(0, "q", 2)    # a -> c

    cocycles = []

    # --- 4 families in delta = 1 (each of size m) ---
    # F1 (r = 0..m-1): (b0 -> c_{1+r} : p3) + (c1 -> a_r : p41) [at r=0: a_0=b0, p412]
    for r in range(m):
        if r == 0:
            terms = [(bn_idx(n, "b0"), bn_idx(m, "c", 1), p3), (bn_idx(n, "c", 1), bn_idx(m, "b0"), p412)]
        else:
            terms = [(bn_idx(n, "b0"), bn_idx(m, "c", 1 + r), p3), (bn_idx(n, "c", 1), bn_idx(m, "a", r), p41)]
        cocycles.append((f"F1_d1_r{r}", terms))

    # F2 (r = 0..m-1): (b0 -> c_{m+1+r} : p3) + (c1 -> a_{m+1+r} : p41)
    for r in range(m):
        terms = [(bn_idx(n, "b0"), bn_idx(m, "c", m + 1 + r), p3), (bn_idx(n, "c", 1), bn_idx(m, "a", m + 1 + r), p41)]
        cocycles.append((f"F2_d1_r{r}", terms))

    # F3 (r = 0..m-1): (b0 -> a_{m-r} : q2) + (a_{2n} -> c_{m-r} : q14)
    for r in range(m):
        terms = [(bn_idx(n, "b0"), bn_idx(m, "a", m - r), q2), (bn_idx(n, "a", 2 * n), bn_idx(m, "c", m - r), q14)]
        cocycles.append((f"F3_d1_r{r}", terms))

    # F4: r=0 is (b0->b1:e_b) + (c1->a_m:p41) + (a_{2n}->c_{m+1}:q14)
    cocycles.append(("F4_d1_r0", [
        (bn_idx(n, "b0"), bn_idx(m, "b1"), e_b),
        (bn_idx(n, "c", 1), bn_idx(m, "a", m), p41),
        (bn_idx(n, "a", 2 * n), bn_idx(m, "c", m + 1), q14),
    ]))
    # F4 (r = 1..m-1): (a_{2n+1-r}->c_{m+1+r}:q14)? Wait: check b_2->b_2: (a_3->c_3:q14)+(c_4->b1:q3)!
    # In general for r = 1..m-1: (a_{2n-r} -> c_{m+1+...}) — check!
    # In b_m, c_{2m} -> b1 via q3? NO, c_{m+1} -> b1 via q3!
    # And in b_n, a_{2n} -> b0 via q2, a_n -> b1 via p2!
    # In b_2, a_3 -> c_3 (q14) and c_4 -> b1 (q3)! Wait: c_4 has q_3 to b1? No! In b_2, c_3 -> b1 (q3)!
    # Wait: in print_mor_basis_b1_b1 for b_2->b_2, index was 1-based bottom c_3, a_3, c_4, a_4:
    #   bottom chain is b1 <-q3- c_3 <-p23- a_3 <-q32- c_4 <-p23- a_4 <-q2- b0!
    #   Check c_4 --q3--> b1?! NO! In build_bn(2), vertices are:
    #     0=b0, 1=c1, 2=a1, 3=c2, 4=a2, 5=b1, 6=c3, 7=a3, 8=c4, 9=a4
    #     segs: 5--q214-->6 (c3), 6--p41-->7 (a3), 7--q14-->8 (c4), 8--p41-->9 (a4), 9--q143-->0 (b0)
    #   So c_3 (6) -> b1 (5) via q3, a_3 (7) -> c_4 (8) via q14, c_4 (8) -> a_3 (7) via q32!
    #   OH! In print_mor_basis_b1_b1, vname returned c_4 for index 8, Wait: index 8 IS c_4, and 7 IS a_3!
    #   So (a_3->c_3:q14) + (c_4->b1:q3) means:
    #     in b_n: a_3 (7) --q14--> c_4 (8), so f o d has (a_3 -> b1 : q143); and c_4 (8) --q32--> ... no, c_4 (8) has incoming q32 from a_3 (7) -> q14 from a_3 to c_3 -> c_3 has q3 to b1 => q143!
    #   AHA!! For r = 1..m-1: in b_n, a_{2n-r} --q14--> c_{2n+1-r}; in b_m, c_{m+1} --q3--> b1!
    #   WAIT: for n=2, m=2, r=1: a_{4-1}=a_3, c_{5-1}=c_4, so (a_{2n-r} -> c_{m+1} : q14) + (c_{2n+1-r} -> b1 : q3)!!
    for r in range(1, m):
        cocycles.append((f"F4_d1_r{r}", [
            (bn_idx(n, "a", 2 * n - r), bn_idx(m, "c", m + 1), q14),
            (bn_idx(n, "c", 2 * n + 1 - r), bn_idx(m, "b1"), q3),
        ]))

    # --- 4 families in delta = 0 (each of size m) ---
    # G1 (r = 0..m-1): (a_{n-r} -> b0 : p2) + sum_{j=1..r} [(c_{n-r+j} -> c_j : e_c) + (a_{n-r+j} -> a_j : e_a)] + (b1 -> c_{r+1} : p3)
    for r in range(m):
        terms = [(bn_idx(n, "a", n - r), bn_idx(m, "b0"), p2)]
        for j in range(1, r + 1):
            terms.append((bn_idx(n, "c", n - r + j), bn_idx(m, "c", j), e_c))
            terms.append((bn_idx(n, "a", n - r + j), bn_idx(m, "a", j), e_a))
        terms.append((bn_idx(n, "b1"), bn_idx(m, "c", r + 1), p3))
        cocycles.append((f"G1_d0_r{r}", terms))

    # G2 (r = 0..m-1): (c_{n-r} -> b0 : q3) + (a_{n-r} -> a_{2m-r} : e_a) + sum_{j=1..r}[(c_{n-r+j} -> c_{2m-r+j} : e_c)+(a_{n-r+j} -> a_{2m-r+j} : e_a)] + (b1 -> c_{2m-r} : p3)?
    # Check (n=2,m=2):
    #   r=0: (c_2->b0:q3) + (a_2->a_4:e_a) + (b1->c_4:p3)
    #   r=1: (c_1->b0:q3) + (a_1->a_4:e_a) + (c_2->c_4:e_c) + (a_2->a_3:e_a) + (b1->c_3:p3)
    #   WAIT: bottom indices decrease: 2m, 2m-1, ...!
    for r in range(m):
        terms = [(bn_idx(n, "c", n - r), bn_idx(m, "b0"), q3)]
        for j in range(r + 1):
            terms.append((bn_idx(n, "a", n - r + j), bn_idx(m, "a", 2 * m - j), e_a))
            if j < r:
                terms.append((bn_idx(n, "c", n - r + j + 1), bn_idx(m, "c", 2 * m - j), e_c))
        terms.append((bn_idx(n, "b1"), bn_idx(m, "c", 2 * m - r), p3))
        cocycles.append((f"G2_d0_r{r}", terms))

    # G3 (r = 0..m-1): dual of G2 on bottom of b_n -> top of b_m!
    # Check (n=2,m=2):
    #   r=0: (b1->a_1:q2) + (c_{n+1}->c_1:e_c) + (a_{n+1}->b0:p2)
    #   r=1: (b1->a_2:q2) + (c_{n+1}->c_2:e_c) + (a_{n+1}->a_1:e_a) + (c_{n+2}->c_1:e_c) + (a_{n+2}->b0:p2)
    for r in range(m):
        terms = [(bn_idx(n, "b1"), bn_idx(m, "a", r + 1), q2)]
        for j in range(r + 1):
            terms.append((bn_idx(n, "c", n + 1 + j), bn_idx(m, "c", r + 1 - j), e_c))
            if j < r:
                terms.append((bn_idx(n, "a", n + 1 + j), bn_idx(m, "a", r - j), e_a))
        terms.append((bn_idx(n, "a", n + 1 + r), bn_idx(m, "b0"), p2))
        cocycles.append((f"G3_d0_r{r}", terms))

    # G4: r=0 is the projection/shift map (sending b_n onto b_m along the bottom/top!):
    #   Check (n=2,m=1): (a_1->b0:p2) + (c_2->c_1:e_c) + (a_2->a_1:e_a) + (b1->b1:e_b) + (c_3->c_2:e_c) + (a_3->a_2:e_a) + (c_4->b0:q3)!
    #   Check (n=m): identity map!
    terms0 = []
    if n > m:
        terms0.append((bn_idx(n, "a", n - m), bn_idx(m, "b0"), p2))
    else:
        terms0.append((bn_idx(n, "b0"), bn_idx(m, "b0"), e_b))
    for j in range(1, m + 1):
        terms0.append((bn_idx(n, "c", n - m + j), bn_idx(m, "c", j), e_c))
        terms0.append((bn_idx(n, "a", n - m + j), bn_idx(m, "a", j), e_a))
    terms0.append((bn_idx(n, "b1"), bn_idx(m, "b1"), e_b))
    for j in range(1, m + 1):
        terms0.append((bn_idx(n, "c", n + j), bn_idx(m, "c", m + j), e_c))
        terms0.append((bn_idx(n, "a", n + j), bn_idx(m, "a", m + j), e_a))
    if n > m:
        terms0.append((bn_idx(n, "c", n + m + 1), bn_idx(m, "b0"), q3))
    cocycles.append(("G4_d0_r0", terms0))

    # G4 (r = 1..m-1): (b1->a_{2m+1-r}:q2) + ... + (c_{n+r+1}->b0:q3)
    # Check (n=2,m=2, r=1): (b1->a_3:q2) + (c_3->c_3:e_c) + (a_3->a_3:e_a) + (c_4->c_4:e_c) + (a_4->a_4:e_a) + (c_4->b0:q3)??
    # Look at output: (b1->a_3:q2) + (c_3->c_3:e_c) + (a_3->a_3:e_a) + (c_4->b0:q3) [wait: 4 terms! c_3->c_3, a_3->a_3, then c_4->b0:q3!
    # Wait! In b_2, 6=c_3, 7=a_3, 8=c_4, 9=a_4; output said (b1->a_3:q2) + (c_3->c_4:e_c) + (a_3->a_4:e_a) + (c_4->b0:q3)!]
    for r in range(1, m):
        terms = [(bn_idx(n, "b1"), bn_idx(m, "a", m + r), q2)]
        for j in range(m - r):
            terms.append((bn_idx(n, "c", n + 1 + j), bn_idx(m, "c", m + r + 1 + j), e_c))
            terms.append((bn_idx(n, "a", n + 1 + j), bn_idx(m, "a", m + r + 1 + j), e_a))
        terms.append((bn_idx(n, "c", n + 1 + m - r), bn_idx(m, "b0"), q3))
        cocycles.append((f"G4_d0_r{r}", terms))

    assert len(cocycles) == 8 * m
    return cocycles


def main():
    for n in range(1, 5):
        for m in range(1, n + 1):
            bn, bm = build_bn(n), build_bn(m)
            cocycles = build_8m_cocycles(n, m)
            for name, terms in cocycles:
                check_cocycle(f"(n={n},m={m}) {name}", bn, bm, terms)
            # Check bigradings in BOTH Case I and Case II!
            for w_name, w in [("I", (1, 1, -1, -1)), ("II", (1, -1, -1, 1))]:
                d1, a1 = check_curved_undirected("bn", *bn, w)
                d2, a2 = check_curved_undirected("bm", *bm, w)
                m1 = (min(a1.values()) + max(a1.values())) // 2
                m2 = (min(a2.values()) + max(a2.values())) // 2
                dist = Counter()
                for name, terms in cocycles:
                    gs = {grading_of_term(t, d1, a1, d2, a2, w) for t in terms}
                    assert len(gs) == 1, f"Inhomogeneous {name}: {gs}"
                    d, a = next(iter(gs))
                    dist[(d, a - (m2 - m1))] += 1
                if w_name == "I":
                    exp = Counter()
                    for d in (0.0, 1.0):
                        exp[(d, -2)] += m
                        exp[(d, 0)] += 2 * m
                        exp[(d, 2)] += m
                else:
                    exp = Counter()
                    for k in range(m):
                        r = 2 * (n + m - 1 - 2 * k)
                        for du, c in [(-2, 1), (0, 2), (2, 1)]:
                            exp[(0.0, -r + du)] += c
                            exp[(1.0, +r + du)] += c
                assert dist == exp, f"Mismatch (n={n},m={m}) Case {w_name}:\n  got {sorted(dist.items())}\n  exp {sorted(exp.items())}"
            print(f"  (n={n}, m={m}): ALL {8*m} explicit cocycles VERIFIED (D=0, homogeneous, exact Case I & II bigradings)!")


if __name__ == "__main__":
    main()
