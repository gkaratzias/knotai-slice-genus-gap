"""Verify the exact curved type D mapping cone isomorphism:
  Cone(psi_n : b_1 -> b_{n-1})  ≃  b_n
via Gaussian elimination of the single identity arrow (b_0^{(1)} --e_b--> b_top^{(n-1)})!

Also check:
  1. d(psi_n) == 0 in Mor(b_1, b_{n-1}) for n = 2, 3, 4, 5, 6
  2. d^2 == p_4 + q_4 on Cone(psi_n)
  3. Exact Gaussian elimination of (b_0^{(1)} -> b_top^{(n-1)}) produces EXACTLY b_n
     (note: check carefully about the p3/q3 arrows and whether we get b_n verbatim
     or with extra arrows!)
  4. Verify induced maps f_bot, g_top match the canonical cone inclusion & projection!
"""
from __future__ import annotations

import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[3]
AUDIT = ROOT / "v9_deep_structure" / "counterexamples_and_audit"
sys.path.insert(0, str(AUDIT))

from test_general_slopes_and_B import build_in_pq
from test_zibrowius_pairing import alg_alex, alg_dst, alg_elem, alg_mul
from verify_lemma_B_and_det2 import check_curved_undirected

IDEM_NAME = {0: "a", 1: "b", 2: "c", 3: "d"}


def build_psi_n(n: int):
    """psi_n : b_1 -> b_{n-1} (n >= 2).
    In b_1 (6 gens):
      0=b0, 1=c1, 2=a1, 3=b_top, 4=c'1, 5=a'1
    In b_m (m=n-1, 4m+2 gens):
      0=b0, 1..2m = c1..a_m, 2m+1=b_top, 2m+2..4m+1 = c'1..a'_m
    """
    m = n - 1
    return [
        (0, 2 * m + 1, alg_elem(1, "e", 0)),  # b0^(1) -> b_top^(m), e_b
        (1, 2 * m, alg_elem(2, "p", 2)),      # c1^(1) -> a_m^(m), p2
        (5, 2 * m + 2, alg_elem(0, "q", 2)),  # a'1^(1) -> c'1^(m), q2
    ]


def mor_diff(terms, c1, c2):
    idems1, arrows1 = c1
    idems2, arrows2 = c2
    in1 = defaultdict(list)
    for x, y, el in arrows1:
        in1[y].append((x, el))
    out2 = defaultdict(list)
    for x, y, el in arrows2:
        out2[x].append((y, el))
    res = Counter()
    for x, y, el in terms:
        assert el[0] == idems1[x] and alg_dst(el) == idems2[y]
        for z, beta in out2[y]:
            prod = alg_mul(el, beta)
            if prod is not None:
                res[(x, z, prod)] ^= 1
        for w0, alpha in in1[x]:
            prod = alg_mul(alpha, el)
            if prod is not None:
                res[(w0, y, prod)] ^= 1
    return {k for k, v in res.items() if v}


def gaussian_eliminate_edge(idems, arrows, x0: int, y0: int):
    """Eliminate a single e-arrow x0 --e--> y0 in a type D structure over F_2.
    For every u --alpha--> y0 (u != x0) and x0 --beta--> v (v != y0), add u --alpha*beta--> v (mod 2).
    """
    cnt = Counter()
    for u, v, el in arrows:
        if (u, v) == (x0, y0):
            assert el[2] == 0
            continue
        cnt[(u, v, el)] ^= 1
    to_y0 = [(u, el) for (u, v, el) in arrows if v == y0 and u != x0]
    from_x0 = [(v, el) for (u, v, el) in arrows if u == x0 and v != y0]
    for u, alpha in to_y0:
        for v, beta in from_x0:
            prod = alg_mul(alpha, beta)
            if prod is not None:
                cnt[(u, v, prod)] ^= 1
    # Remove x0 and y0
    keep = [i for i in range(len(idems)) if i not in (x0, y0)]
    remap = {old: new for new, old in enumerate(keep)}
    new_idems = [idems[i] for i in keep]
    new_arrows = [(remap[u], remap[v], el) for (u, v, el), val in cnt.items() if val and u in remap and v in remap]
    return new_idems, new_arrows, remap


def main():
    _, cB1 = build_in_pq(0, 1, 1, 0)
    for n in (2, 3, 4, 5, 6):
        m = n - 1
        _, cBm = build_in_pq(0, 1, m, 0)
        _, cBn = build_in_pq(0, 1, n, 0)
        psi = build_psi_n(n)
        dpsi = mor_diff(psi, cB1, cBm)
        assert len(dpsi) == 0, f"n={n}: d(psi) != 0: {dpsi}"

        # Build Cone(psi): generators 0..4m+1 are b_{m}, generators 4m+2..4m+7 are b_1
        off = len(cBm[0])
        cone_idems = list(cBm[0]) + list(cB1[0])
        cone_arrows = list(cBm[1]) + [(u + off, v + off, el) for (u, v, el) in cB1[1]]
        cone_arrows += [(u + off, v, el) for (u, v, el) in psi]

        # Check d^2 == p4 + q4 on Cone(psi) for BOTH w_H and w_D
        d2_H, a_H = check_curved_undirected(f"Cone_H({n})", cone_idems, cone_arrows, (1, -1, -1, 1))
        d2_D, a_D = check_curved_undirected(f"Cone_D({n})", cone_idems, cone_arrows, (1, -1, 1, -1))
        # Check d2 shift of psi_n
        psi_d2 = {d2_H[v] - d2_H[u + off] + el[2] for (u, v, el) in psi}
        psi_aH = {a_H[v] - a_H[u + off] + sum(alg_alex(el)[i] * (1, -1, -1, 1)[i] for i in range(4)) for (u, v, el) in psi}
        assert psi_d2 == {2}, f"psi d2 shift = {psi_d2}"
        assert psi_aH == {0}, f"psi aH shift (in cone) = {psi_aH}"

        # Check Gaussian elimination of x0 = off + 0 (b0^(1)), y0 = 2m + 1 (b_top^(m))
        g_idems, g_arrows, remap = gaussian_eliminate_edge(cone_idems, cone_arrows, off + 0, 2 * m + 1)
        assert len(g_idems) == len(cBn[0])
        # Build explicit isomorphism from g -> b_n!
        # In b_n (size 4n+2):
        #   0..2m     <- 0..2m of b_m
        #   2m+1..2n+5:
        #     c_n (2n-1=2m+1) <- off+1 (c1 of b1)
        #     a_n (2n  =2m+2) <- off+2 (a1 of b1)
        #     b_top(2n+1=2m+3) <- off+3 (b_top of b1)
        #     c'1 (2n+2=2m+4) <- off+4 (c'1 of b1)
        #     a'1 (2n+3=2m+5) <- off+5 (a'1 of b1)
        #     c'2..a'_n (2n+4..4n+1) <- 2m+2..4m+1 of b_m
        iso = {}
        for i in range(2 * m + 1):
            iso[remap[i]] = i
        for j in range(1, 6):
            iso[remap[off + j]] = 2 * m + j
        for k in range(2 * m):
            iso[remap[2 * m + 2 + k]] = 2 * m + 6 + k
        assert len(iso) == len(g_idems) and set(iso.values()) == set(range(len(cBn[0])))
        # Check idems and arrows match b_n EXACTLY!
        for gi, bi in iso.items():
            assert g_idems[gi] == cBn[0][bi]
        mapped_arrows = {(iso[u], iso[v], el) for (u, v, el) in g_arrows}
        target_arrows = set(cBn[1])
        only_in_cone = mapped_arrows - target_arrows
        only_in_bn = target_arrows - mapped_arrows
        print(
            f"n={n}: d(psi)=0, d^2 OK, len(g)={len(g_idems)}=={len(cBn[0])}, "
            f"extra={len(only_in_cone)}, missing={len(only_in_bn)}"
        )
        if only_in_cone or only_in_bn:
            print("  only_in_cone:", sorted(only_in_cone))
            print("  only_in_bn:  ", sorted(only_in_bn))
        assert len(only_in_cone) == 0 and len(only_in_bn) == 0

    print("\nEXACT MAPPING CONE ISOMORPHISM Cone(psi_n : b_1 -> b_{n-1}) ≅ b_n VERIFIED FOR n = 2..6!")


if __name__ == "__main__":
    main()
