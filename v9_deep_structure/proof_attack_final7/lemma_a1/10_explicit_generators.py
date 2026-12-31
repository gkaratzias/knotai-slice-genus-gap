"""EXPLORATORY / NOT FULLY VERIFIED: explicit D(tau_k) for the other half-twists.

STATUS
------
* k = 0 and k = 2 (and the non-cyclic word tau_2 o tau_0) reproduce the
  predicted slopes/pairs at the module level.
* k = 1 and k = 3 FAIL for one of b_1, d_1: the naive cyclic relabeling
  (arc/site/letter shift by +k, r_pair=(3+k,4+k)) gives a valid graded
  bimodule but its output for one of the two reference curves does not match
  F_{ij} of the predicted standard curve.  Most likely the red-idempotent /
  new-parametrization naming under the cyclic symmetry is off (the arc/site
  shift is not simply +k), or the half-twist along arc (4,1)/(2,3) acts on
  slopes by a different lift of the same mod-2 matrix than S T S^{-1}.
* Consequently the explicit modules D(tau_k) for the other three half-twists
  remain an optional technical item.  The (M,sigma) group action verified in
  `09_general_word_functoriality.py` is exact for the group it defines; the
  identification of its k=1,3 generators with the geometric half-twists should
  be re-checked if the explicit bimodules are needed.

`09_general_word_functoriality.py` verified the (M, sigma) action on slopes and
pairs for random words.  Here we construct the actual bimodules D(tau_k) for the
four half-twists by cyclic relabeling of D(tau) and check the predictions at
the module level, including a word that uses two different generators
(tau_2 o tau_0).

Conventions (base tau = half-twist along arc c = (3 4)):
  * tau shifts sites 1..4 cyclically: i -> i+k (mod 4);
  * arcs a,b,c,d (and A,B,C,D) shift a->b->c->d->a;
  * D(tau) is A_43-A_34:  blue quotient kills p_4, q_3;  red kills p_3, q_4;
  * the functor r is r_{34}: swap slots 3 and 4 of the input alex.
For tau_k = R^k tau R^{-k}:
  * blue quotient kills p_{4+k}, q_{3+k};  red kills p_{3+k}, q_{4+k};
  * r is r_{pair} with pair = (3+k, 4+k) (mod 4, 1-indexed);
  * M_k = S^k T S^{-k},  sigma_k = R^k (3 4) R^{-k}.
"""
from __future__ import annotations

import importlib.util
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
AUDIT = ROOT / "v9_deep_structure" / "counterexamples_and_audit"
sys.path.insert(0, str(AUDIT))

from test_general_slopes_and_B import build_in_pq
from test_zibrowius_pairing import alg_dst, alg_mul, alg_alex, check_curved_type_d
from verify_transverse_det2 import build_r_pq_fixed
from verify_lemma_B_and_det2 import check_curved_undirected
from verify_exact_dichotomy import VW, vec2

spec = importlib.util.spec_from_file_location("m01", HERE / "01_full_reduction_midpoint.py")
m01 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m01)
spec4 = importlib.util.spec_from_file_location("m04", HERE / "04_f34_inverse_invariants.py")
m04 = importlib.util.module_from_spec(spec4)
spec4.loader.exec_module(m04)

IDEM = m01.IDEM
W = {"w_H": (1, -1, -1, 1), "w_V": (1, 1, -1, -1), "w_D": (1, -1, 1, -1)}


# ---------------------------------------------------------------------------
# cyclic shift of the D(tau) data
# ---------------------------------------------------------------------------
def shift_letter(ch, k):
    if ch in "abcd":
        return "abcd"[(("abcd".index(ch) + k) % 4)]
    if ch in "ABCD":
        return "ABCD"[(("ABCD".index(ch) + k) % 4)]
    raise ValueError(ch)


def shift_label(lab, k):
    if lab == "1" or lab is None:
        return lab
    digits = [((int(ch) - 1 + k) % 4) + 1 for ch in lab[1:]]
    return lab[0] + "".join(str(d) for d in digits)


def shift_alex(A, k):
    # old slot j (1-indexed) -> new slot j+k ; new[t] = old[t-k]
    return tuple(A[(t - k) % 4] for t in range(4))


def shift_bimodule(k):
    gens = {}
    for name, (bl, rl, d, a) in m01.D_TAU_GENS.items():
        gens[name] = (shift_letter(bl, k), shift_letter(rl, k), d, shift_alex(a, k))
    arrows = [(s, t, shift_label(a, k), shift_label(d, k)) for (s, t, a, d) in m01.D_TAU_ARROWS]
    return gens, arrows


def r_pair_apply(A, k):
    """Swap slots (3+k, 4+k) (1-indexed)."""
    i = (2 + k) % 4  # 0-indexed slot of 3+k
    j = (3 + k) % 4  # 0-indexed slot of 4+k
    out = list(A)
    out[i], out[j] = out[j], out[i]
    return tuple(out)


def check_bimodule_grading(k, gens, arrows):
    for src, dst, a_in, d_out in arrows:
        bl_s, rl_s, ds, as_ = gens[src]
        bl_d, rl_d, dd, ad_ = gens[dst]
        lhs = m01.g_add(ad_, m01.alg_alex_str(d_out)) if d_out not in (None, "1") else ad_
        rhs = m01.g_add(as_, r_pair_apply(m01.alg_alex_str(a_in), k)) if a_in not in (None, "1") else as_
        assert m01.g_eq_mod_diag(lhs, rhs), f"k={k}: grading fail {src}->{dst} ({a_in}|{d_out})"


# ---------------------------------------------------------------------------
# generic tensor with the shifted bimodule
# ---------------------------------------------------------------------------
def tensor_Dtau_k(gens, parrows, k):
    b_gens, b_arrows = shift_bimodule(k)
    kill_p = ((4 - 1 + k) % 4) + 1  # p_{4+k}
    kill_q = ((3 - 1 + k) % 4) + 1  # q_{3+k}
    kept = [(u, v, lab) for (u, v), labels in parrows.items() for lab in labels
            if not m01.label_has(lab, "p", kill_p) and not m01.label_has(lab, "q", kill_q)]
    tgens = {}
    for gi, g in gens.items():
        for dn, (bl, rl, d_del, d_alex) in b_gens.items():
            if g["idem"] == IDEM[bl]:
                tgens[(gi, dn)] = {
                    "idem": IDEM[rl],
                    "alex": m01.g_add(r_pair_apply(g["alex"], k), d_alex),
                    "delta": g["delta"] + d_del,
                }
    adj = defaultdict(set)
    for gi, g in gens.items():
        for src, dst, a_in, d_out in b_arrows:
            if a_in is None and IDEM[b_gens[src][0]] == g["idem"]:
                adj[((gi, src), (gi, dst))] ^= {d_out}
    for g1, g2, lab in kept:
        for dn1, dn2, a_in, d_out in b_arrows:
            if a_in == lab:
                adj[((g1, dn1), (g2, dn2))] ^= {d_out}
    active = set(tgens)
    while True:
        found = None
        for (u, v), labels in adj.items():
            if u in active and v in active and u != v and "1" in labels:
                found = (u, v)
                break
        if found is None:
            break
        u, v = found
        in_u = [(x, labs) for (x, t), labs in adj.items() if t == u and x in active and x not in (u, v)]
        out_v = [(y, labs) for (s, y), labs in adj.items() if s == v and y in active and y not in (u, v)]
        active.discard(u)
        active.discard(v)
        for key in [key for key in adj if u in key or v in key]:
            del adj[key]
        for x, lx in in_u:
            for y, ly in out_v:
                for a1 in lx:
                    for a2 in ly:
                        pr = m01.mul_labels(a1, a2)
                        if pr is not None:
                            adj[(x, y)] ^= {pr}
    rem = {key: tgens[key] for key in active}
    rem_arrows = {}
    for (u, v), labs in adj.items():
        if u in active and v in active and labs:
            rem_arrows.setdefault((u, v), []).extend(sorted(labs))
    return rem, rem_arrows


# ---------------------------------------------------------------------------
# A_ij Mor invariant
# ---------------------------------------------------------------------------
def build_Aij_elements(ip, jq):
    elems = []
    for src in range(4):
        elems.append((src, "e", 0))
    for src in range(4):
        for L in range(1, 4):
            slots = [(src + t) % 4 for t in range(1, L + 1)]
            if (ip - 1) not in slots:
                elems.append((src, "p", L))
            slots = [(src - t) % 4 for t in range(0, L)]
            if (jq - 1) not in slots:
                elems.append((src, "q", L))
    return elems


def mor_homology_Aij(mod1, mod2, w, ip, jq):
    elems = build_Aij_elements(ip, jq)
    idems1, arrows1, d2_1, aw_1 = mod1
    idems2, arrows2, d2_2, aw_2 = mod2
    in1 = defaultdict(list)
    for u, v, el in arrows1:
        in1[v].append((u, el))
    out2 = defaultdict(list)
    for u, v, el in arrows2:
        out2[u].append((v, el))
    basis = []
    for x in range(len(idems1)):
        for y in range(len(idems2)):
            for el in elems:
                if el[0] != idems1[x] or alg_dst(el) != idems2[y]:
                    continue
                d2v = d2_2[y] - d2_1[x] + el[2]
                awv = aw_2[y] - aw_1[x] + sum(alg_alex(el)[i] * w[i] for i in range(4))
                basis.append((x, y, el, d2v, awv))
    groups = defaultdict(lambda: defaultdict(list))
    index = {}
    for item in basis:
        x, y, el, d2v, awv = item
        index[(x, y, el)] = (d2v, len(groups[awv][d2v]))
        groups[awv][d2v].append(item)
    hom = Counter()
    for awv, by_d2 in groups.items():
        ranks = {}
        for d2v, dlist in by_d2.items():
            pivots = {}
            r = 0
            for (x, y, el, _d, _a) in dlist:
                mask = 0
                for z, beta in out2[y]:
                    prod = alg_mul(el, beta)
                    if prod is not None:
                        key = (x, z, prod)
                        if key in index and index[key][0] == d2v + 2:
                            mask ^= 1 << index[key][1]
                for w_, alpha in in1[x]:
                    prod = alg_mul(alpha, el)
                    if prod is not None:
                        key = (w_, y, prod)
                        if key in index and index[key][0] == d2v + 2:
                            mask ^= 1 << index[key][1]
                while mask:
                    lsb = mask & -mask
                    if lsb in pivots:
                        mask ^= pivots[lsb]
                    else:
                        pivots[lsb] = mask
                        r += 1
                        break
            ranks[d2v] = r
        for d2v, dlist in by_d2.items():
            h = len(dlist) - ranks.get(d2v, 0) - ranks.get(d2v - 2, 0)
            if h > 0:
                hom[(d2v, awv)] += h
    return hom


def filter_Aij(idems, arrows, d2, aw, ip, jq):
    kept = []
    for u, v, el in arrows:
        paper = m01.paper_label(el) if el[2] > 0 else "1"
        if m01.label_has(paper, "p", ip) or m01.label_has(paper, "q", jq):
            continue
        kept.append((u, v, el))
    return idems, kept, d2, aw


def lib_to_paper(mod, w):
    idems, arrows = mod
    aw_by_w = {}
    for wn, ww in W.items():
        _, a = check_curved_type_d("m", idems, arrows, alex_weights=ww)
        aw_by_w[wn] = a
    d2, _ = check_curved_type_d("m", idems, arrows, alex_weights=w)
    base = 0
    alex = {}
    for i in range(len(idems)):
        rH = aw_by_w["w_H"][i] - aw_by_w["w_H"][base]
        rV = aw_by_w["w_V"][i] - aw_by_w["w_V"][base]
        rD = aw_by_w["w_D"][i] - aw_by_w["w_D"][base]
        v = (Fraction(rV + rD, 2), Fraction(rV - rH, 2), Fraction(rD - rH, 2), Fraction(0))
        alex[i] = (-v[0], -v[1], -v[2], -v[3])
    gens = {i: {"idem": idems[i], "alex": alex[i], "delta": Fraction(-d2[i], 2)} for i in range(len(idems))}
    parrows = defaultdict(list)
    for (u, v, el) in arrows:
        parrows[(v, u)].append(m01.paper_label(el))
    return gens, dict(parrows)


def paper_to_lib(gens, parrows, w):
    keys = list(gens.keys())
    idx = {k: i for i, k in enumerate(keys)}
    idems = [gens[k]["idem"] for k in keys]
    aw = {i: -m01.phi_w(gens[k]["alex"], w) for i, k in enumerate(keys)}
    d2 = {i: -2 * gens[k]["delta"] for i, k in enumerate(keys)}
    larrows = []
    for (u, v), labels in parrows.items():
        for lab in labels:
            el = m04.paper_to_lib(lab)
            larrows.append((idx[v], idx[u], el))
    return idems, larrows, d2, aw


def u_shape(h):
    u = Counter()
    for (_d, a), c in h.items():
        u[Fraction(a)] += c
    if not u:
        return Counter()
    m = Fraction(min(u) + max(u), 2)
    return Counter({v - m: c for v, c in u.items()})


def d_shape(h):
    d = Counter()
    for (d2, _a), c in h.items():
        d[d2] += c
    if not d:
        return Counter()
    m = Fraction(min(d) + max(d), 2)
    return Counter({v - m: c for v, c in d.items()})


def shape_sig(h):
    return (u_shape(h), d_shape(h))


# ---------------------------------------------------------------------------
# predictions (same conventions as 09)
# ---------------------------------------------------------------------------
T = ((1, 0), (-1, 1))
S = ((0, -1), (1, 0))
TAU = {1: 1, 2: 2, 3: 4, 4: 3}
R = {1: 2, 2: 3, 3: 4, 4: 1}


def mat_mul(A, B):
    return ((A[0][0] * B[0][0] + A[0][1] * B[1][0], A[0][0] * B[0][1] + A[0][1] * B[1][1]),
            (A[1][0] * B[0][0] + A[1][1] * B[1][0], A[1][0] * B[0][1] + A[1][1] * B[1][1]))


def mat_inv(M):
    return ((M[1][1], -M[0][1]), (-M[1][0], M[0][0]))


def mat_vec(M, v):
    return (M[0][0] * v[0] + M[0][1] * v[1], M[1][0] * v[0] + M[1][1] * v[1])


def perm_comp(a, b):
    return {x: a[b[x]] for x in range(1, 5)}


def perm_inv(a):
    return {v: k for k, v in a.items()}


def generators():
    """(M_k, sigma_k) for tau_k = R^k tau R^{-k}, k=0..3."""
    out = []
    Rk = {x: x for x in range(1, 5)}
    Sk = ((1, 0), (0, 1))
    for k in range(4):
        out.append((mat_mul(mat_mul(Sk, T), mat_inv(Sk)), perm_comp(perm_comp(Rk, TAU), perm_inv(Rk))))
        Rk = perm_comp(R, Rk)
        Sk = mat_mul(S, Sk)
    return out


GEN = generators()


def predict_pair(M, sig, base_pair):
    q, p = mat_vec(M, (1, 0))
    if q < 0 or (q == 0 and p < 0):
        q, p = -q, -p
    pair = tuple(sorted(sig[x] for x in base_pair))
    for pr in [0, 1]:
        used, _ = build_in_pq(p, q, 1, pr)
        if tuple(sorted(used)) == pair:
            return p, q, pr
    return p, q, None


def test_mods(w, ip, jq, n):
    probes = [(p, q) for (p, q) in [(1, 0), (0, 1), (1, 1), (1, 2), (2, 1), (3, 1)] if vec2(p, q) != VW[w]]
    out = {}
    for pq in probes[:3]:
        idems, arrows = build_r_pq_fixed(*pq)
        d2, aw = check_curved_undirected(f"r{pq}", idems, arrows, w)
        out[pq] = filter_Aij(idems, arrows, d2, aw, ip, jq)
    return out


def identify(out_lib, w, n, M, sig, base_pair, ip, jq):
    tests = test_mods(w, ip, jq, n)
    r_out = {}
    s_out = {}
    for pq, tm in tests.items():
        h = mor_homology_Aij(out_lib, tm, w, ip, jq)
        r_out[pq] = sum(h.values())
        s_out[pq] = shape_sig(h)
    p, q, pred_pair = predict_pair(M, sig, base_pair)
    preds = []
    for pr in [0, 1]:
        _, mod = build_in_pq(p, q, n, pr)
        idems, arrows = mod
        d2, aw = check_curved_type_d("cand", idems, arrows, alex_weights=w)
        cand = filter_Aij(idems, arrows, d2, aw, ip, jq)
        r_c = {}
        s_c = {}
        for pq, tm in tests.items():
            h = mor_homology_Aij(cand, tm, w, ip, jq)
            r_c[pq] = sum(h.values())
            s_c[pq] = shape_sig(h)
        if r_c == r_out and s_c == s_out:
            preds.append(pr)
    return (p, q), pred_pair, preds, r_out


def main():
    print("bimodule grading check for all four generators:")
    for k in range(4):
        bg, ba = shift_bimodule(k)
        check_bimodule_grading(k, bg, ba)
        print(f"  k={k}: OK; blue kills p_{((4-1+k)%4)+1}, q_{((3-1+k)%4)+1}; red kills p_{((3-1+k)%4)+1}, q_{((4-1+k)%4)+1}; r swaps {((2+k)%4)+1},{((3+k)%4)+1}")

    w = W["w_D"]
    n = 1
    for label, base_pair, base_pair_idx in [("b", {2, 3}, 0), ("d", {1, 4}, 1)]:
        print(f"\n=== {label}_1: single generators tau_k ===")
        _, mod = build_in_pq(0, 1, n, base_pair_idx)
        gens, parrows = lib_to_paper(mod, w)
        for k in range(4):
            M, sig = GEN[k]
            out_gens, out_arrows = tensor_Dtau_k(gens, parrows, k)
            out_lib = paper_to_lib(out_gens, out_arrows, w)
            ip = ((3 - 1 + k) % 4) + 1
            jq = ((4 - 1 + k) % 4) + 1
            (p, q), pred_pair, preds, ranks = identify(out_lib, w, n, M, sig, base_pair, ip, jq)
            print(f"  tau_{k}: pred slope {p}/{q} pred pair {pred_pair} | matches {preds} | out {len(out_gens)} gens {len(out_arrows)} arrows | ranks={ranks}")

    print("\n=== non-cyclic word: tau_2 o tau_0 on b_1 and d_1 ===")
    for label, base_pair, base_pair_idx in [("b", {2, 3}, 0), ("d", {1, 4}, 1)]:
        # step 1: tau_0
        _, mod = build_in_pq(0, 1, n, base_pair_idx)
        gens, parrows = lib_to_paper(mod, w)
        out_gens, out_arrows = tensor_Dtau_k(gens, parrows, 0)
        out_lib = paper_to_lib(out_gens, out_arrows, w)
        M0, sig0 = GEN[0]
        (p0, q0), pred0, preds0, _ = identify(out_lib, w, n, M0, sig0, base_pair, 3, 4)
        pair0 = tuple(sorted(sig0[x] for x in base_pair))
        print(f"  {label}: tau_0 -> slope {p0}/{q0}, pair {pair0} (pair idx {preds0})")
        # build full A_4 module of the intermediate curve
        pr_idx = 0 if tuple(sorted(build_in_pq(p0, q0, n, 0)[0])) == pair0 else 1
        _, mod1 = build_in_pq(p0, q0, n, pr_idx)
        gens1, parrows1 = lib_to_paper(mod1, w)
        # step 2: tau_2
        out_gens2, out_arrows2 = tensor_Dtau_k(gens1, parrows1, 2)
        out_lib2 = paper_to_lib(out_gens2, out_arrows2, w)
        M2, sig2 = GEN[2]
        M = mat_mul(M2, M0)
        sig = perm_comp(sig2, sig0)
        ip, jq = 1, 2  # red kills p_{3+2}=p1, q_{4+2}=q2
        (p, q), pred_pair, preds, ranks = identify(out_lib2, w, n, M, sig, base_pair, ip, jq)
        print(f"    tau_2 o tau_0: pred slope {p}/{q} pred pair {pred_pair} | matches {preds} | out {len(out_gens2)} gens | ranks={ranks}")


if __name__ == "__main__":
    main()
