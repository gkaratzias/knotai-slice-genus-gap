"""Inverse F_34, step 1: invariants of the A_34 module.

The D(tau) output is a type D structure over A_34 = A_4/(p_3=q_4=0).
`F_34` is the identity on immersed curves, so the curve of the output can be
identified by the homology of its morphism spaces (the classification
invariant):  H_*(Mor_{A_34}(M, N))  depends only on the two curves.

Since A_34 is finite-dimensional (p-runs avoid p_3, q-runs avoid q_4), the
Mor complex is finite and can be computed exactly.

Test: compare H_*(Mor_{A_34}(output, F_34(r(p/q)))) with the same invariant for
candidate curves F_34(i_n(s; pair)).  The output was probed to have the
Phi_w-shapes of i_1(1/1; pair); here we test module-level (curve-level)
agreement via the Mor homology.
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

from test_zibrowius_pairing import alg_dst, alg_mul, alg_alex, build_bn, build_dn, build_r0, check_curved_type_d
from test_general_slopes_and_B import build_in_pq
from verify_transverse_det2 import build_r_pq_fixed
from verify_lemma_B_and_det2 import check_curved_undirected

spec = importlib.util.spec_from_file_location("m01", HERE / "01_full_reduction_midpoint.py")
m01 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m01)

W = {"w_H": (1, -1, -1, 1), "w_V": (1, 1, -1, -1), "w_D": (1, -1, 1, -1)}


# ---------------------------------------------------------------------------
# A_34 algebra elements (library convention: (src, type, length))
# paper p_3 = 0-indexed slot 2 ; paper q_4 = 0-indexed slot 3
# ---------------------------------------------------------------------------
def build_A34_elements():
    elems = []
    for src in range(4):
        elems.append((src, "e", 0))
    for src in range(4):
        for typ in ("p", "q"):
            for L in range(1, 4):  # length 4 words contain p3 or q4 and vanish in A_34
                if typ == "p":
                    slots = [(src + k) % 4 for k in range(1, L + 1)]
                else:
                    slots = [(src - k) % 4 for k in range(0, L)]
                if typ == "p" and 2 in slots:
                    continue  # p_3 = 0
                if typ == "q" and 3 in slots:
                    continue  # q_4 = 0
                elems.append((src, typ, L))
    return elems


A34_ELEMS = build_A34_elements()


def a_w(el, w):
    ea = alg_alex(el)
    return sum(ea[i] * w[i] for i in range(4))


def mor_homology_A34(mod1, mod2, w):
    idems1, arrows1, d2_1, aw_1 = mod1
    idems2, arrows2, d2_2, aw_2 = mod2
    in1 = defaultdict(list)
    for u, v, el in arrows1:
        in1[v].append((u, el))
    out2 = defaultdict(list)
    for u, v, el in arrows2:
        out2[u].append((v, el))

    # basis: (x,y,el) with el in A_34, source=idem1[x], dest=idem2[y]
    basis = []  # (x,y,el,d2,aw)
    for x in range(len(idems1)):
        for y in range(len(idems2)):
            for el in A34_ELEMS:
                if el[0] != idems1[x] or alg_dst(el) != idems2[y]:
                    continue
                d2v = d2_2[y] - d2_1[x] + el[2]
                awv = aw_2[y] - aw_1[x] + a_w(el, w)
                basis.append((x, y, el, d2v, awv))

    # group by (aw, d2)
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


# ---------------------------------------------------------------------------
# modules in library convention
# ---------------------------------------------------------------------------
def paper_to_lib(label):
    if label == "1":
        return None
    t = label[0]
    L = len(label) - 1
    f = int(label[1])
    s = (f - 2) % 4 if t == "p" else (f - 1) % 4
    el = (s, t, L)
    assert m01.paper_label(el) == label
    return el


def output_module_A34(name, w, n=1):
    """Convert the paper-convention D(tau) output module to library convention."""
    gens, arrows = m01.tensor_and_reduce(name, n)
    keys = list(gens.keys())
    idx = {k: i for i, k in enumerate(keys)}
    idems = [gens[k]["idem"] for k in keys]
    aw = {i: -m01.phi_w(gens[k]["alex"], w) for i, k in enumerate(keys)}
    d2 = {i: -2 * gens[k]["delta"] for i, k in enumerate(keys)}
    larrows = []
    for (u, v), labels in arrows.items():
        for lab in labels:
            el = paper_to_lib(lab)
            assert el is not None
            larrows.append((idx[v], idx[u], el))
    return idems, larrows, d2, aw


def filter_A34(idems, arrows, d2, aw):
    """Apply F_34 (kill p_3 and q_4) to a library module."""
    kept = []
    for u, v, el in arrows:
        paper = m01.paper_label(el) if el[2] > 0 else "1"
        if m01.label_has(paper, "p", 3) or m01.label_has(paper, "q", 4):
            continue
        kept.append((u, v, el))
    return idems, kept, d2, aw


def library_module_with_gradings(idems, arrows, w):
    """d2, aw of a curved library module (e.g. r(p/q) or build_in_pq curve)."""
    d2, aw = check_curved_type_d("m", idems, arrows, alex_weights=w)
    return idems, arrows, d2, aw


def candidate_A34(p, q, n, pair, w):
    _, mod = build_in_pq(p, q, n, pair)
    idems, arrows = mod
    d2, aw = check_curved_type_d("cand", idems, arrows, alex_weights=w)
    return filter_A34(idems, arrows, d2, aw)


def r_A34(p, q, w):
    idems, arrows = build_r_pq_fixed(p, q)
    d2, aw = check_curved_undirected(f"r({p}/{q})", idems, arrows, w)
    return filter_A34(idems, arrows, d2, aw)


def fmt(hom):
    if not hom:
        return "0"
    return " + ".join(f"{c}*d^{d/2:g}*u^{a}" for (d, a), c in sorted(hom.items()))


def main():
    print(f"A_34 has {len(A34_ELEMS)} algebra elements (finite-dimensional).")
    wname, w = "w_H", W["w_H"]
    w = W["w_H"]

    from verify_exact_dichotomy import VW, vec2

    tests = [(1, 1), (1, 2), (3, 1), (3, 2), (1, 4), (2, 3)]
    tests = [(p, q) for (p, q) in tests if vec2(p, q) != VW[w]]
    print("\n=== test modules: F_34(r(p/q)) ===")
    test_mods = {}
    for (p, q) in tests:
        test_mods[(p, q)] = r_A34(p, q, w)
        print(f"  r({p}/{q}): {len(test_mods[(p,q)][0])} gens, {len(test_mods[(p,q)][1])} arrows")

    print("\n=== output module tau(b_1) ===")
    out = output_module_A34("b", w)
    print(f"  {len(out[0])} gens, {len(out[1])} arrows")
    print("  Mor ranks with tests:")
    out_ranks = {}
    for pq in tests:
        h = mor_homology_A34(out, test_mods[pq], w)
        out_ranks[pq] = sum(h.values())
        print(f"    r{pq}: total={sum(h.values())} | {fmt(h)}")

    print("\n=== candidates F_34(i_1(p/q; pair)) ===")
    cands = []
    for (p, q) in [(1, 1), (-1, 1), (1, -1), (0, 1), (2, 1), (1, 2)]:
        for pair in [0, 1]:
            try:
                mod = candidate_A34(p, q, 1, pair, w)
                ranks = {}
                for pq in tests:
                    h = mor_homology_A34(mod, test_mods[pq], w)
                    ranks[pq] = sum(h.values())
                match = ranks == out_ranks
                print(f"  i_1({p}/{q}; pair={pair}): {len(mod[0])} gens {len(mod[1])} arrows | ranks={ranks} | MATCH={match}")
                if match:
                    cands.append((p, q, pair, mod))
            except Exception as e:
                print(f"  i_1({p}/{q}; pair={pair}): ERR {type(e).__name__} {e}")

    if cands:
        print("\n=== detailed match ===")
        p, q, pair, mod = cands[0]
        print(f"  candidate i_1({p}/{q}; pair={pair})")
        for pq in tests:
            h1 = mor_homology_A34(out, test_mods[pq], w)
            h2 = mor_homology_A34(mod, test_mods[pq], w)
            print(f"  r{pq}: out={fmt(h1)} | cand={fmt(h2)}")
    else:
        print("\n  no candidate matched all test invariants.")


if __name__ == "__main__":
    main()
