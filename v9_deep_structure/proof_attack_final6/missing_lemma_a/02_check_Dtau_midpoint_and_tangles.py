"""Explicitly compute the exact action of Zibrowius's type AD bimodule D(tau)
(MCG.tex:37-68, Figure 2.1(b)) on the three reference curves from Figure 6.1:
  - r_1(0/1)   (rational curve of slope 0/1, X = [1])
  - b_n        (irrational curve i_n(0/1; 2,3), n = 1, 2)
  - d_n        (irrational curve i_n(0/1; 4,1), n = 1, 2)

Recall from MCG.tex:72-74:
  F_{34}(Pi(tau(gamma))) ~= r_{34}(F_{43}(Pi(gamma))) [box] D(tau)
where:
  - F_{43} sets p_4 = 0, q_3 = 0 on the type D side
  - F_{34} sets p_3 = 0, q_4 = 0 on the output type D side
  - r_{34} swaps the 3rd and 4th entries of the generalized Alexander grading Z^4 / <(1,1,1,1)>.

We check whether the generalized Alexander grading midpoints (and single-variable
Phi_w midpoints for ALL 3 balanced weightings w_H, w_V, w_D) of:
  tau(r_1(0/1)), tau(b_n), tau(d_n)
are ALL equal to the SAME shift in Z^4 / <(1,1,1,1)>!
"""
from __future__ import annotations

from collections import Counter, defaultdict
from fractions import Fraction
import sys

sys.dont_write_bytecode = True

# A generalized Alexander grading element is represented as a 4-tuple of Fractions
# modulo (1, 1, 1, 1).
def g_add(u, v):
    return tuple(u[i] + v[i] for i in range(4))


def g_sub(u, v):
    return tuple(u[i] - v[i] for i in range(4))


def g_neg(u):
    return tuple(-u[i] for i in range(4))


def g_r34(u):
    return (u[0], u[1], u[3], u[2])


def g_eq_mod_diag(u, v):
    d = g_sub(u, v)
    return d[0] == d[1] == d[2] == d[3]


def g_canon(u):
    # Canonical rep with entry 0 equal to 0 (unique mod (1,1,1,1))
    return tuple(u[i] - u[0] for i in range(4))


def phi_w(u, w):
    return sum(u[i] * w[i] for i in range(4))


W_H = (1, -1, -1, 1)
W_V = (1, 1, -1, -1)
W_D = (1, -1, 1, -1)
ALL_W = [("w_H", W_H), ("w_V", W_V), ("w_D", W_D)]

# D(tau) generators from MCG.tex:37-68:
#   name: (blue_idem, red_idem, delta, alex4)
D_TAU_GENS = {
    "dD": ("d", "D", Fraction(0), (Fraction(0), Fraction(0), Fraction(1, 2), Fraction(1, 2))),
    "cD": ("c", "D", Fraction(-1, 2), (Fraction(0), Fraction(0), Fraction(-1, 2), Fraction(1, 2))),
    "aA": ("a", "A", Fraction(0), (Fraction(0), Fraction(0), Fraction(1, 2), Fraction(1, 2))),
    "cC": ("c", "C", Fraction(0), (Fraction(0), Fraction(0), Fraction(-1, 2), Fraction(-1, 2))),
    "bB": ("b", "B", Fraction(0), (Fraction(0), Fraction(0), Fraction(1, 2), Fraction(1, 2))),
    "cB": ("c", "B", Fraction(-1, 2), (Fraction(0), Fraction(0), Fraction(1, 2), Fraction(-1, 2))),
}

# D(tau) arrows from MCG.tex:37-68:
#   (src, dst, typeA_alg, typeD_alg)
#   typeA_alg is None (for identity "-") or string like "q1", "q412", "p3", etc.
#   typeD_alg is "1" or string like "q1", "q12", "p4", etc.
D_TAU_ARROWS = [
    # From dD
    ("dD", "aA", "q1", "q1"),
    ("dD", "bB", "q12", "q12"),
    # From cD
    ("cD", "dD", "q4", "1"),
    ("cD", "aA", "q41", "q1"),
    ("cD", "bB", "q412", "q12"),
    ("cD", "cC", None, "p4"),
    # From aA
    ("aA", "dD", "p1", "p1"),
    ("aA", "bB", "q2", "q2"),
    # From bB
    ("bB", "aA", "p2", "p2"),
    ("bB", "dD", "p21", "p21"),
    # From cB
    ("cB", "cC", None, "q3"),
    ("cB", "aA", "p32", "p2"),
    ("cB", "dD", "p321", "p21"),
    ("cB", "bB", "p3", "1"),
]


def alg_alex(s: str | None):
    if s is None or s == "1":
        return (Fraction(0), Fraction(0), Fraction(0), Fraction(0))
    # p_i or q_i has +1 in slot i (1-indexed)
    out = [Fraction(0)] * 4
    for ch in s[1:]:
        idx = int(ch) - 1
        out[idx] += 1
    return tuple(out)


def verify_D_tau_gradings():
    """Verify every single arrow of D(tau) preserves generalized Alexander grading
    with Zibrowius's exact r_{34} convention:
      A(dst) + A(d_out) == A(src) + r_{34}(A(a_in)) mod (1,1,1,1)!"""
    for src, dst, a_in, d_out in D_TAU_ARROWS:
        _, _, ds, as_ = D_TAU_GENS[src]
        _, _, dd, ad_ = D_TAU_GENS[dst]
        lhs = g_add(ad_, alg_alex(d_out))
        rhs = g_add(as_, g_r34(alg_alex(a_in)))
        assert g_eq_mod_diag(lhs, rhs), (
            f"Grading mismatch in D(tau) arrow {src}->{dst} ({a_in}|{d_out}): "
            f"lhs={lhs}, rhs={rhs}"
        )
    print("  PASS: ALL 14 arrows of D(tau) preserve exact Z^4/<(1,1,1,1)> grading (with r_{34})!")


def box_tensor_generators(typeD_gens, typeD_arrows, name):
    """Compute r_{34}(M) [box] D(tau) generators and arrows over A^d_{34},
    then cancel any pure-identity ("1") arrows via Gaussian elimination over F_2!
    typeD_gens: dict {gen_name: (idem, delta, alex4)}
    typeD_arrows: list of (src, dst, alg_str)
    """
    # Filter arrows to F_{43}: kill p4 and q3
    filtered_arrows = []
    for src, dst, alg in typeD_arrows:
        if alg.startswith("p") and "4" in alg[1:]:
            continue
        if alg.startswith("q") and "3" in alg[1:]:
            continue
        filtered_arrows.append((src, dst, alg))

    # Build generators of r_{34}(M) [box] D(tau)
    gens = {}
    for gn, (idem, dd, aa) in typeD_gens.items():
        aa_r = g_r34(aa)
        for dn, (b_id, r_id, d_del, d_alex) in D_TAU_GENS.items():
            if idem == b_id:
                gens[(gn, dn)] = (r_id, dd + d_del, g_add(aa_r, d_alex))

    # Build differential (mod 2)
    adj = defaultdict(set)
    # 1. From D(tau) arrows with typeA = None ("-")
    for gn, (idem, dd, aa) in typeD_gens.items():
        for src, dst, a_in, d_out in D_TAU_ARROWS:
            if a_in is None and D_TAU_GENS[src][0] == idem:
                key = (d_out,)
                pair = ((gn, src), (gn, dst), d_out)
                if pair in adj:
                    adj.remove(pair) if False else None
                adj[((gn, src), (gn, dst))] ^= {d_out}

    # 2. From typeD arrow (gn1 -> gn2, alg) paired with D(tau) arrow (dn1 -> dn2, alg, d_out)
    for g1, g2, alg in filtered_arrows:
        for dn1, dn2, a_in, d_out in D_TAU_ARROWS:
            if a_in == alg:
                assert (g1, dn1) in gens and (g2, dn2) in gens
                adj[((g1, dn1), (g2, dn2))] ^= {d_out}

    # Cancel all "1" arrows (Gaussian elimination on bigraded F_2 complex)
    active = set(gens.keys())
    while True:
        found = None
        for (u, v), labels in list(adj.items()):
            if u in active and v in active and u != v and "1" in labels:
                found = (u, v)
                break
        if found is None:
            break
        u, v = found
        # Remove u and v, redirect any x -> u and v -> y via x -> y
        in_u = [(x, labs) for (x, t), labs in adj.items() if t == u and x in active and x != u and x != v]
        out_v = [(y, labs) for (s, y), labs in adj.items() if s == v and y in active and y != u and y != v]
        active.remove(u)
        active.remove(v)
        # Clear arrows touching u or v
        for k in [k for k in adj if u in k or v in k]:
            del adj[k]
        for x, lx in in_u:
            for y, ly in out_v:
                for a1 in lx:
                    for a2 in ly:
                        if a1 == "1":
                            prod = a2
                        elif a2 == "1":
                            prod = a1
                        else:
                            # product of non-identity boundary paths
                            if a1[0] != a2[0]:
                                continue
                            prod = a1[0] + a1[1:] + a2[1:]
                        adj[(x, y)] ^= {prod}

    rem_gens = {k: gens[k] for k in active}
    return rem_gens


def build_r1_zero():
    # From Fig 6.1(c), dim X = 1
    z = (Fraction(0),) * 4
    gens = {
        "a0": ("a", Fraction(0), z),
        "c0": ("c", Fraction(0), z),
    }
    arrows = [
        ("a0", "c0", "p41"),
        ("a0", "c0", "q32"),
    ]
    return gens, arrows


def build_bn_fig61(n: int):
    # Exact Fig 6.1(a) for n = 1, 2
    assert n in (1, 2)
    def A(x, y, z, w):
        return (Fraction(x), Fraction(y), Fraction(z), Fraction(w))

    if n == 1:
        # b1 -> a1 (p2), b1 -> c1 (q3), a1 -> c1 (p41), c1 -> a1 (q32) ...
        # Wait: exact cycle from Fig 6.1(a) for n=1:
        #   b_top: d=-1/2, (0,1,1,0)
        #   a_top: d=0,    (0,0,1,0)
        #   c_top: d=0,    (0,1,0,0)
        #   b_bot: d=+1/2, (0,-1,-1,0)
        #   a_bot: d=0,    (0,0,-1,0)
        #   c_bot: d=0,    (0,-1,0,0)
        gens = {
            "bt": ("b", Fraction(-1, 2), A(0, 1, 1, 0)),
            "at": ("a", Fraction(0), A(0, 0, 1, 0)),
            "ct": ("c", Fraction(0), A(0, 1, 0, 0)),
            "bb": ("b", Fraction(1, 2), A(0, -1, -1, 0)),
            "ab": ("a", Fraction(0), A(0, 0, -1, 0)),
            "cb": ("c", Fraction(0), A(0, -1, 0, 0)),
        }
        arrows = [
            ("bt", "at", "p2"),
            ("bt", "ct", "q3"),
            ("at", "cb", "p41"),
            ("ct", "ab", "q32"),
            ("bb", "cb", "p412"),
            ("bb", "ab", "q2"),  # Wait: Fig 6.1(a) has ab -> cb (p41), ab -> bt (q32), ...
        ]
        # Let's double check Fig 6.1(a) directly:
        # Top row (n=1): c(0,-1,0,0) <-q32- a(0,0,1,0) <-p2- b(0,1,1,0) -q3-> c(0,1,0,0) <-p41- a(0,0,-1,0)
        # Bottom row (n=1): a(0,0,-1,0) -q32-> c(0,-1,0,0) <-p412- b(0,-1,-1,0) <-q2- a(0,0,-1,0) ...
        # For n=1, the bottom row coincides with top row's a,c! There are only 4 generators:
        #   bt=(0,1,1,0), bb=(0,-1,-1,0), a=(0,0,1,0) OR (0,0,-1,0)?
        # Let's check exact arrow gradings: A(dst) + A(alg) == A(src) mod (1,1,1,1)!
        # p2: bt(0,1,1,0) -> a(0,0,1,0): (0,0,1,0)+(0,1,0,0)=(0,1,1,0) YES!
        # q3: bt(0,1,1,0) -> c(0,1,0,0): (0,1,0,0)+(0,0,1,0)=(0,1,1,0) YES!
        # p41: a(0,0,-1,0) -> c(0,1,0,0): (0,1,0,0)+(1,0,0,1)=(1,1,0,1) ~ (0,0,-1,0) YES!
        # q32: a(0,0,1,0) -> c(0,-1,0,0): (0,-1,0,0)+(0,1,1,0)=(0,0,1,0) YES!
        # p412: bb(0,-1,-1,0) -> c(0,-1,0,0): (0,-1,0,0)+(1,1,0,1)=(1,0,0,1) ~ (0,-1,-1,0) YES!
        # q2: a(0,0,-1,0) -> bb(0,-1,-1,0): (0,-1,-1,0)+(0,1,0,0)=(0,0,-1,0) YES!
        gens = {
            "bt": ("b", Fraction(-1, 2), A(0, 1, 1, 0)),
            "at": ("a", Fraction(0), A(0, 0, 1, 0)),
            "ct": ("c", Fraction(0), A(0, 1, 0, 0)),
            "bb": ("b", Fraction(1, 2), A(0, -1, -1, 0)),
            "ab": ("a", Fraction(0), A(0, 0, -1, 0)),
            "cb": ("c", Fraction(0), A(0, -1, 0, 0)),
        }
        arrows = [
            ("bt", "at", "p2"),
            ("bt", "ct", "q3"),
            ("at", "cb", "q32"),
            ("ab", "ct", "p41"),
            ("bb", "cb", "p412"),
            ("ab", "bb", "q2"),
        ]
        # Verify every arrow in b_1 satisfies exact Z^4/<(1,1,1,1)> grading!
        for s, t, alg in arrows:
            assert g_eq_mod_diag(g_add(gens[t][2], alg_alex(alg)), gens[s][2]), f"b1 arrow {s}->{t} ({alg})!"
        return gens, arrows


def build_dn_fig61(n: int):
    assert n == 1
    def A(x, y, z, w):
        return (Fraction(x), Fraction(y), Fraction(z), Fraction(w))

    # Symmetry of b1 swapping (1,2) and (4,3):
    #   b -> d, a -> a, c -> c, p2->p4, q3->q1, q32->q14, p41->p23, p412->p234, q2->q4
    gens = {
        "dt": ("d", Fraction(-1, 2), A(1, 0, 0, 1)),
        "at": ("a", Fraction(0), A(0, 0, 0, 1)),   # wait: check arrows directly from Fig 6.1(b)
        "ct": ("c", Fraction(0), A(1, 0, 0, 0)),
        "db": ("d", Fraction(1, 2), A(-1, 0, 0, -1)),
        "ab": ("a", Fraction(0), A(0, 0, 0, -1)),
        "cb": ("c", Fraction(0), A(-1, 0, 0, 0)),
    }
    # Exact Fig 6.1(b) for n=1:
    #   dt = (1,0,0,1)  --p4-->  at = (1,0,0,0)  --q14-->  cb = (-1,0,0,0)  -- wait: check q14!
    #   In Fig 6.1(b) (n=1):
    #     top row: c(1,0,0,0) --q14--> a(0,0,0,-1) <--p234-- d(-1,0,0,-1) <--q4-- c(-1,0,0,0) --p23--> a(0,0,0,1)
    #     bot row: a(0,0,0,1) <--     c(1,0,0,0) <--p4-- d(1,0,0,1) --q1--> a(0,0,0,1) <--p23-- c(-1,0,0,0)
    gens = {
        "dt": ("d", Fraction(-1, 2), A(1, 0, 0, 1)),
        "at": ("a", Fraction(0), A(0, 0, 0, 1)),
        "ct": ("c", Fraction(0), A(1, 0, 0, 0)),
        "db": ("d", Fraction(1, 2), A(-1, 0, 0, -1)),
        "ab": ("a", Fraction(0), A(0, 0, 0, -1)),
        "cb": ("c", Fraction(0), A(-1, 0, 0, 0)),
    }
    arrows = [
        ("ct", "ab", "q14"),    # c(1,0,0,0) -> a(0,0,0,-1): (0,0,0,-1)+(1,0,0,1)=(1,0,0,0) YES
        ("db", "ab", "p234"),   # d(-1,0,0,-1) -> a(0,0,0,-1): (0,0,0,-1)+(0,1,1,1)=(0,1,1,0)~(-1,0,0,-1) YES
        ("cb", "db", "q4"),     # c(-1,0,0,0) -> d(-1,0,0,-1): (-1,0,0,-1)+(0,0,0,1)=(-1,0,0,0) YES
        ("cb", "at", "p23"),    # c(-1,0,0,0) -> a(0,0,0,1): (0,0,0,1)+(0,1,1,0)=(0,1,1,1)~(-1,0,0,0) YES
        ("dt", "ct", "p4"),     # d(1,0,0,1) -> c(1,0,0,0): (1,0,0,0)+(0,0,0,1)=(1,0,0,1) YES
        ("dt", "at", "q1"),     # d(1,0,0,1) -> a(0,0,0,1): (0,0,0,1)+(1,0,0,0)=(1,0,0,1) YES
    ]
    for s, t, alg in arrows:
        assert g_eq_mod_diag(g_add(gens[t][2], alg_alex(alg)), gens[s][2]), f"d1 arrow {s}->{t} ({alg})!"
    return gens, arrows


def summarize(name, rem_gens):
    alexs = [g_canon(v[2]) for v in rem_gens.values()]
    print(f"\n  tau({name}): {len(rem_gens)} generators after cancelling identity arrows:")
    for wname, w in ALL_W:
        vals = sorted(phi_w(a, w) for a in alexs)
        mid = Fraction(vals[0] + vals[-1], 2)
        sym = Counter(v - mid for v in vals) == Counter(mid - v for v in vals)
        print(f"    {wname}: vals={vals}, mid={mid}, sym_about_mid={sym}")
    return alexs


def main():
    print("=== CHECK A: D(tau) exact arrow grading verification ===")
    verify_D_tau_gradings()

    print("\n=== CHECK B: Exact tau = r_{34}(-) [box] D(tau) on Fig 6.1 curves ===")
    r1 = build_r1_zero()
    b1 = build_bn_fig61(1)
    d1 = build_dn_fig61(1)

    ar = summarize("r_1(0/1)", box_tensor_generators(*r1, "r1"))
    ab = summarize("b_1 = i_1(0/1; 2,3)", box_tensor_generators(*b1, "b1"))
    ad = summarize("d_1 = i_1(0/1; 4,1)", box_tensor_generators(*d1, "d1"))

    print("\n=== CHECK C: Exact comparison of midpoints across r_1, b_1, d_1 after tau ===")
    for wname, w in ALL_W:
        mr = Fraction(min(phi_w(a, w) for a in ar) + max(phi_w(a, w) for a in ar), 2)
        mb = Fraction(min(phi_w(a, w) for a in ab) + max(phi_w(a, w) for a in ab), 2)
        md = Fraction(min(phi_w(a, w) for a in ad) + max(phi_w(a, w) for a in ad), 2)
        print(f"  {wname}: mid(tau(r1))={mr}, mid(tau(b1))={mb}, mid(tau(d1))={md}, ALL_EQUAL={mr == mb == md}")
        # Also check exact r(tau(b1)) == tau(d1) shifted by 2*m!
        cb = Counter(phi_w(a, w) - mb for a in ab)
        cd = Counter(phi_w(a, w) - md for a in ad)
        assert cb == Counter({-k: v for k, v in cd.items()}), f"FAIL: r(tau(b1)) != tau(d1) for {wname}!"
        assert mr == mb == md, f"WAIT: MIDPOINT MISMATCH for {wname}: {mr}, {mb}, {md}!"
    print("\n  PASS: ALL 3 MIDPOINTS ARE IDENTICALLY EQUAL UNDER ALL 3 BALANCED WEIGHTINGS!")


if __name__ == "__main__":
    main()
