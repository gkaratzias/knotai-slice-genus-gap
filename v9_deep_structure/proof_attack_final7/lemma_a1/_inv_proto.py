"""Probe: identify tau(b_1) as a standard irrational curve i_n(s; pair) by
matching the F_34-reduced graded module against the D(tau) output."""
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

from test_zibrowius_pairing import build_bn, build_dn, build_r0, check_curved_type_d
from test_general_slopes_and_B import build_in_pq
from verify_transverse_det2 import build_r_pq_fixed

spec = importlib.util.spec_from_file_location("m01", HERE / "01_full_reduction_midpoint.py")
m01 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m01)

W = {"w_H": (1, -1, -1, 1), "w_V": (1, 1, -1, -1), "w_D": (1, -1, 1, -1)}


def library_to_paper(module):
    """idems, library arrows -> idems, paper arrows (reversed), and paper alex
    reconstructed from the three weightings (up to a global diagonal constant)."""
    idems, arrows = module
    aw = {}
    for wn, w in W.items():
        _, a = check_curved_type_d("m", idems, arrows, alex_weights=w)
        aw[wn] = a
    base = 0
    alex = {}
    for i in range(len(idems)):
        rH = aw["w_H"][i] - aw["w_H"][base]
        rV = aw["w_V"][i] - aw["w_V"][base]
        rD = aw["w_D"][i] - aw["w_D"][base]
        v = (
            Fraction(rV + rD, 2),
            Fraction(rV - rH, 2),
            Fraction(rD - rH, 2),
            Fraction(0),
        )
        alax = (-v[0], -v[1], -v[2], -v[3])  # -a = Phi(paper alex) + const
        alex[i] = alax
    rev = [(v, u, m01.paper_label(el)) for (u, v, el) in arrows]
    return idems, rev, alex


def reduce_paper(gens, arrows, kill):
    kept = [(u, v, lab) for u, v, lab in arrows if not any(m01.label_has(lab, t, i) for t, i in kill)]
    adj = defaultdict(set)
    for u, v, lab in kept:
        adj[(u, v)] ^= {lab}
    active = set(gens)
    while True:
        found = None
        for (u, v), labs in adj.items():
            if u in active and v in active and u != v and "1" in labs:
                found = (u, v)
                break
        if found is None:
            break
        u, v = found
        inu = [(x, l) for (x, t), l in adj.items() if t == u and x in active and x not in (u, v)]
        outv = [(y, l) for (s, y), l in adj.items() if s == v and y in active and y not in (u, v)]
        active.discard(u)
        active.discard(v)
        for k in [k for k in adj if u in k or v in k]:
            del adj[k]
        for x, lx in inu:
            for y, ly in outv:
                for a1 in lx:
                    for a2 in ly:
                        pr = m01.mul_labels(a1, a2)
                        if pr is not None:
                            adj[(x, y)] ^= {pr}
    return {k: gens[k] for k in active}


def multiset(gens, alex, w):
    return Counter(m01.phi_w(alex[k], w) for k in gens)


def shape(ctr):
    mid = Fraction(min(ctr) + max(ctr), 2)
    return Counter({v - mid: c for v, c in ctr.items()}), mid


def main():
    # output modules: tau(b_1), tau(d_1), tau(r_1)
    out = {}
    for name in ["b", "d", "r1"]:
        rem, _ = m01.tensor_and_reduce(name, 1)
        out[name] = rem
        print(f"tau({name}): {len(rem)} gens")
        for wn, w in W.items():
            ctr = Counter(m01.phi_w(g["alex"], w) for g in rem.values())
            sh, mid = shape(ctr)
            print(f"   {wn}: mid={mid} shape={dict(sorted(sh.items()))}")

    print("\n=== search standard curves i_1(p/q; pair) whose F_34 reduction matches ===")
    slopes = [(1, 1), (-1, 1), (3, 1), (1, 3), (2, 3), (3, 2), (2, 1), (1, 2), (1, 0), (-1, 0), (0, 1), (1, -1)]
    for n in [1]:
        for (p, q) in slopes:
            for pair in [0, 1]:
                try:
                    pair_used, mod = build_in_pq(p, q, n, pair)
                    idems, rev, alex = library_to_paper(mod)
                    # paper-convention gens
                    gens = {i: {"idem": idems[i], "alex": alex[i]} for i in range(len(idems))}
                    rem = reduce_paper(gens, rev, [("p", 3), ("q", 4)])
                    shapes = {}
                    for wn, w in W.items():
                        ctr = Counter(m01.phi_w(g["alex"], w) for g in rem.values())
                        sh, mid = shape(ctr)
                        shapes[wn] = (dict(sorted(sh.items())), mid)
                    print(f"  i_{n}({p}/{q};pair={pair}): {len(rem)} gens | " +
                          " | ".join(f"{wn}:mid={shapes[wn][1]},shape={shapes[wn][0]}" for wn in ["w_H", "w_V", "w_D"]))
                except Exception as e:
                    print(f"  i_{n}({p}/{q};pair={pair}): ERR {type(e).__name__} {e}")


if __name__ == "__main__":
    main()
