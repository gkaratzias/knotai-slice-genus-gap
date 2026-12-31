"""Words of length >= 2: iterate D(tau) on the full A_4 modules.

The inverse F_34 (05) gives the full A_4 modules
    tau(b_n) = build_in_pq(-1,1,n,0),   tau(d_n) = build_in_pq(-1,1,n,1).
Now we apply D(tau) again, i.e. compute tau^2(b_n), tau^2(d_n), ... and identify
each step against the standard curves i_n(-m/1; pair) via the A_34 Mor
homology invariant (04).

Expected pattern: tau^m maps slope 0/1 -> -m/1, and
    tau^m(b_n) = i_n(-m/1; pair 0),   tau^m(d_n) = i_n(-m/1; pair 1).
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
from test_zibrowius_pairing import check_curved_type_d
from verify_transverse_det2 import build_r_pq_fixed
from verify_exact_dichotomy import VW, vec2

spec = importlib.util.spec_from_file_location("m01", HERE / "01_full_reduction_midpoint.py")
m01 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m01)
spec4 = importlib.util.spec_from_file_location("m04", HERE / "04_f34_inverse_invariants.py")
m04 = importlib.util.module_from_spec(spec4)
spec4.loader.exec_module(m04)

W = {"w_H": (1, -1, -1, 1), "w_V": (1, 1, -1, -1), "w_D": (1, -1, 1, -1)}
IDEM = m01.IDEM


# ---------------------------------------------------------------------------
# library module -> paper module (gens with alex/delta, paper arrows)
# ---------------------------------------------------------------------------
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


def paper_to_library_A34(gens, parrows, w):
    keys = list(gens.keys())
    idx = {k: i for i, k in enumerate(keys)}
    idems = [gens[k]["idem"] for k in keys]
    aw = {i: -m01.phi_w(gens[k]["alex"], w) for i, k in enumerate(keys)}
    d2 = {i: -2 * gens[k]["delta"] for i, k in enumerate(keys)}
    larrows = []
    for (u, v), labels in parrows.items():
        for lab in labels:
            el = m04.paper_to_lib(lab)
            assert el is not None
            larrows.append((idx[v], idx[u], el))
    return idems, larrows, d2, aw


# ---------------------------------------------------------------------------
# generic F_43 -> D(tau) -> full 1-cancellation on a paper module
# ---------------------------------------------------------------------------
def tensor_Dtau_paper(gens, parrows):
    kept = [(u, v, lab) for (u, v), labels in parrows.items() for lab in labels
            if not m01.label_has(lab, "p", 4) and not m01.label_has(lab, "q", 3)]
    tgens = {}
    for gi, g in gens.items():
        for dn, (b_id, r_id, d_del, d_alex) in m01.D_TAU_GENS.items():
            if g["idem"] == IDEM[b_id]:
                tgens[(gi, dn)] = {
                    "idem": IDEM[r_id],
                    "alex": m01.g_add(m01.g_r34(g["alex"]), d_alex),
                    "delta": g["delta"] + d_del,
                }
    adj = defaultdict(set)
    for gi, g in gens.items():
        for src, dst, a_in, d_out in m01.D_TAU_ARROWS:
            if a_in is None and IDEM[m01.D_TAU_GENS[src][0]] == g["idem"]:
                adj[((gi, src), (gi, dst))] ^= {d_out}
    for g1, g2, lab in kept:
        for dn1, dn2, a_in, d_out in m01.D_TAU_ARROWS:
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
        for k in [k for k in adj if u in k or v in k]:
            del adj[k]
        for x, lx in in_u:
            for y, ly in out_v:
                for a1 in lx:
                    for a2 in ly:
                        pr = m01.mul_labels(a1, a2)
                        if pr is not None:
                            adj[(x, y)] ^= {pr}
    rem = {k: tgens[k] for k in active}
    rem_arrows = {}
    for (u, v), labs in adj.items():
        if u in active and v in active and labs:
            rem_arrows.setdefault((u, v), []).extend(sorted(labs))
    return rem, rem_arrows


# ---------------------------------------------------------------------------
def test_modules(w):
    tests_by_w = {
        "w_H": [(1, 1), (1, 2), (3, 1), (1, 4)],
        "w_V": [(0, 1), (1, 1), (2, 1), (3, 1)],
        "w_D": [(1, 0), (0, 1), (2, 1), (1, 2)],
    }
    wname = [k for k, v in W.items() if v == w][0]
    tests = [(p, q) for (p, q) in tests_by_w[wname] if vec2(p, q) != VW[w]]
    return {pq: m04.r_A34(pq[0], pq[1], w) for pq in tests}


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


def mor_invariant(lib_mod, tests, w):
    ranks = {}
    shapes = {}
    for pq, tm in tests.items():
        h = m04.mor_homology_A34(lib_mod, tm, w)
        ranks[pq] = sum(h.values())
        shapes[pq] = (u_shape(h), d_shape(h))
    return ranks, shapes


def identify(out_lib, w, n, m):
    """Find standard curve i_n(-m/1; pair) matching the A_34 Mor invariants."""
    tests = test_modules(w)
    r_out, s_out = mor_invariant(out_lib, tests, w)
    matches = []
    for pair in [0, 1]:
        cand = m04.candidate_A34(-m, 1, n, pair, w)
        r_c, s_c = mor_invariant(cand, tests, w)
        if r_c == r_out and s_c == s_out:
            matches.append(pair)
    return matches, r_out


def main():
    w = W["w_D"]
    for n in [1, 2]:
        print(f"\n================ n={n} (w_D) ================")
        # geometric pair map: tau swaps punctures 3<->4, i.e. sigma=(3 4)
        def sigma_pair(pair):
            swap = {1: 1, 2: 2, 3: 4, 4: 3}
            return tuple(sorted(swap[x] for x in pair))

        for label, pair0 in [("b", 0), ("d", 1)]:
            # start from the full module of the reference curve i_n(0/1; pair0)
            used, mod = build_in_pq(0, 1, n, pair0)
            gens, parrows = lib_to_paper(mod, w)
            ref_pair = used  # e.g. (2,3) for b, (1,4) for d
            print(f"  {label}_n: start i_n(0/1; pair={pair0}) = {ref_pair} -> {len(gens)} gens, {len(parrows)} arrow pairs")
            for m in [1, 2, 3]:
                ref_pair = sigma_pair(ref_pair)
                out_gens, out_arrows = tensor_Dtau_paper(gens, parrows)
                out_lib = paper_to_library_A34(out_gens, out_arrows, w)
                matches, ranks = identify(out_lib, w, n, m)
                # predicted pair at slope -m/1
                pred = None
                for pair in [0, 1]:
                    p_used, _ = build_in_pq(-m, 1, n, pair)
                    if tuple(sorted(p_used)) == ref_pair:
                        pred = pair
                print(f"    m={m}: output {len(out_gens)} gens {len(out_arrows)} arrow pairs | "
                      f"pred pair={pred} ({ref_pair}) | matches i_{n}(-{m}/1; pair={matches}) | ranks={ranks}")
                # continue from the predicted full A_4 module
                _, mod_next = build_in_pq(-m, 1, n, pred)
                gens, parrows = lib_to_paper(mod_next, w)


if __name__ == "__main__":
    main()
