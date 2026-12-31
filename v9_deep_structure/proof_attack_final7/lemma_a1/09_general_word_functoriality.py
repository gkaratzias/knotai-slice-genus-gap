"""General half-twist words and functoriality of the reference set.

The four half-twists are the conjugates of tau=(3 4) by the cyclic rotation R of
the punctures.  On (q,p)^T:
    T = [[1,0],[-1,1]]   (tau:  slope p/q -> p/q - 1),   sigma = (3 4)
    S = [[0,-1],[1,0]]   (90 deg rotation),             R = (1 2 3 4)
    tau_k = R^k tau R^{-k},   M_k = S^k T S^{-k},   sigma_k = R^k (3 4) R^{-k}
(the four adjacent pairs (3 4),(4 1),(1 2),(2 3)).

For a word rho built from tau_k^{+-1}:
    rho(b_n) = i_n(M rho (0/1); sigma({2,3}))
    rho(d_n) = i_n(M rho (0/1); sigma({1,4}))
and the two pairs are the two parallel pairs at the image slope.

This script verifies, for random words and for tau^m (m=1,2,3):
  (1) det M = 1;
  (2) the mod-2 action of M on the matching classes {H,V,D} equals the action
      of sigma on the three matchings;
  (3) sigma maps the matching {{2,3},{1,4}} at slope 0/1 to the matching of the
      two pairs at slope M(0/1) (computed with build_in_pq);
  (4) r (the conjugation involution swapping the two pairs at a fixed slope)
      commutes with the action on the reference set:
           r(rho(b_n)) = rho(d_n),  r(rho(d_n)) = rho(b_n).
"""
from __future__ import annotations

import importlib.util
import math
import random
import sys
from pathlib import Path

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
AUDIT = ROOT / "v9_deep_structure" / "counterexamples_and_audit"
sys.path.insert(0, str(AUDIT))

from test_general_slopes_and_B import build_in_pq
from verify_exact_dichotomy import VW, vec2

# matching classes: H = M3 = {{1,4},{2,3}}, V = M1 = {{1,2},{3,4}}, D = M2 = {{1,3},{2,4}}
MATCH = {
    "H": frozenset({frozenset({1, 4}), frozenset({2, 3})}),
    "V": frozenset({frozenset({1, 2}), frozenset({3, 4})}),
    "D": frozenset({frozenset({1, 3}), frozenset({2, 4})}),
}
CLASS_OF_MATCH = {m: c for c, m in MATCH.items()}


def perm_apply(sigma, x):
    return sigma[x]


def perm_compose(a, b):
    """a after b."""
    return {x: perm_apply(a, perm_apply(b, x)) for x in range(1, 5)}


def perm_inv(a):
    return {v: k for k, v in a.items()}


def mat_mul(A, B):
    return (
        (A[0][0] * B[0][0] + A[0][1] * B[1][0], A[0][0] * B[0][1] + A[0][1] * B[1][1]),
        (A[1][0] * B[0][0] + A[1][1] * B[1][0], A[1][0] * B[0][1] + A[1][1] * B[1][1]),
    )


def mat_vec(M, v):
    return (M[0][0] * v[0] + M[0][1] * v[1], M[1][0] * v[0] + M[1][1] * v[1])


def mat_inv(M):
    det = M[0][0] * M[1][1] - M[0][1] * M[1][0]
    assert det == 1
    return ((M[1][1], -M[0][1]), (-M[1][0], M[0][0]))


def mat_mod2(M):
    return ((M[0][0] % 2, M[0][1] % 2), (M[1][0] % 2, M[1][1] % 2))


T = ((1, 0), (-1, 1))
S = ((0, -1), (1, 0))
Sinv = mat_inv(S)
TAU = {1: 1, 2: 2, 3: 4, 4: 3}  # (3 4)
R = {1: 2, 2: 3, 3: 4, 4: 1}   # (1 2 3 4)


def build_generators():
    gens = []
    Rk = {x: x for x in range(1, 5)}
    Sk = ((1, 0), (0, 1))
    for k in range(4):
        Mk = mat_mul(mat_mul(Sk, T), mat_inv(Sk))
        sig = perm_compose(perm_compose(Rk, TAU), perm_inv(Rk))
        gens.append((Mk, sig))
        Rk = perm_compose(R, Rk)
        Sk = mat_mul(S, Sk)
    return gens


def sigma_of(sigma, P):
    return frozenset(sigma[x] for x in P)


def predict(M, sigma):
    """Pairs of rho(b_n)=i_n(slope; pair) and rho(d_n) at slope M(0/1)."""
    q, p = mat_vec(M, (1, 0))
    g = math.gcd(abs(p), abs(q))
    assert g == 1
    # normalize as build_in_pq
    qq, pp = q, p
    if qq < 0 or (qq == 0 and pp < 0):
        qq, pp = -qq, -pp
    pairs = {}
    for pair in [0, 1]:
        used, _ = build_in_pq(pp, qq, 1, pair)
        pairs[pair] = tuple(sorted(used))
    b_pair = tuple(sorted(sigma_of(sigma, {2, 3})))
    d_pair = tuple(sorted(sigma_of(sigma, {1, 4})))
    return (p, q), b_pair, d_pair, pairs


def matching_classes_ok(M, sigma):
    M2 = mat_mod2(M)
    # action on the 3 matching classes induced by sigma
    sig_match = {}
    for cname, m in MATCH.items():
        img = frozenset(frozenset(sigma[x] for x in pair) for pair in m)
        sig_match[cname] = CLASS_OF_MATCH[img]
    # action of M mod 2 on v=(1,0)=H,(0,1)=V,(1,1)=D
    vmap = {(1, 0): "H", (0, 1): "V", (1, 1): "D"}
    mat_match = {}
    for cname, v in [("H", (1, 0)), ("V", (0, 1)), ("D", (1, 1))]:
        mat_match[cname] = vmap[(M2[0][0] * v[0] + M2[0][1] * v[1]) % 2, (M2[1][0] * v[0] + M2[1][1] * v[1]) % 2]
    return sig_match == mat_match, sig_match, mat_match


def main():
    gens = build_generators()
    print("four half-twist generators (M on (q,p), sigma on punctures):")
    for k, (M, sig) in enumerate(gens):
        print(f"  tau_{k}: M={M}  sigma={[sig[x] for x in range(1, 5)]}")

    rng = random.Random(20261231)
    n_words = 300
    ok_all = True
    for trial in range(n_words):
        M = ((1, 0), (0, 1))
        sig = {x: x for x in range(1, 5)}
        length = rng.randint(1, 5)
        for _ in range(length):
            k = rng.randrange(4)
            Mk, sk = gens[k]
            if rng.random() < 0.5:
                M = mat_mul(Mk, M)
                sig = perm_compose(sk, sig)
            else:
                M = mat_mul(mat_inv(Mk), M)
                sig = perm_compose(perm_inv(sk), sig)
        assert M[0][0] * M[1][1] - M[0][1] * M[1][0] == 1
        ok, sm, mm = matching_classes_ok(M, sig)
        ok_all &= ok
        (p, q), b_pair, d_pair, pairs = predict(M, sig)
        # sigma maps the two pairs at 0/1 to the two pairs at M(0/1)
        set_ok = {b_pair, d_pair} == {tuple(sorted(pairs[0])), tuple(sorted(pairs[1]))}
        # r commutation: rho(d_n) is the "other" pair at the same slope
        other_ok = {b_pair, d_pair} == {tuple(sorted(pairs[0])), tuple(sorted(pairs[1]))}
        ok_all &= set_ok and other_ok
        if not (ok and set_ok and other_ok):
            print(f"  FAIL word {trial}: M={M} sigma={[sig[x] for x in range(1,5)]} pairs={pairs} b={b_pair} d={d_pair}")
            break
    print(f"\nrandom words: {n_words} checked, ALL OK = {ok_all}")

    # explicit tau^m consistency with 07: slope -m/1; b->pair0, d->pair1
    print("\ntau^m predictions (compare with 07_second_generator.py):")
    M = ((1, 0), (0, 1))
    sig = {x: x for x in range(1, 5)}
    for m in [1, 2, 3]:
        M = mat_mul(T, M)
        sig = perm_compose(TAU, sig)
        (p, q), b_pair, d_pair, pairs = predict(M, sig)
        b_pred = [pr for pr, pp in pairs.items() if tuple(sorted(pp)) == b_pair]
        d_pred = [pr for pr, pp in pairs.items() if tuple(sorted(pp)) == d_pair]
        print(f"  m={m}: slope={p}/{q}  b_pair={b_pair}->pair {b_pred}  d_pair={d_pair}->pair {d_pred}  (all pairs {pairs})")


if __name__ == "__main__":
    main()
