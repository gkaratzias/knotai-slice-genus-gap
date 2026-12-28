"""Verify:
1. Exact half-width d_s(p/q) and rank r_s(p/q) scaling with |det(p/q, s)| for:
     - r(s) with v_s != v_w
     - i_n(s; P) (+) i_n(s; Q) with BOTH v_s != v_w AND v_s == v_w (n = 1, 2)
   Crucial check for the unconditional Center-of-Symmetry Proof of c_0(p/q) = const:
   IS alpha_s = lim d_s(p/q) / |det(p/q, s)| > 0 ALWAYS?
2. Real 4-ended tangles via SnapPy knot_floer_homology:
   Check BOTH matching classes (1-component knot closures AND 2-component link closures),
   and check p < 0, p > 0, q in {0, 1, 2, 3, 4, 5}!
   Verify exact conjugation symmetry (mu = 0, mid = 0, palindromic) on every closure!
"""
from __future__ import annotations

import json
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
AUDIT = ROOT / "v9_deep_structure" / "counterexamples_and_audit"
CASE3B = ROOT / "v9_deep_structure" / "case3b_round2"
LEMMA_D = ROOT / "v9_deep_structure" / "lemma_d_hunt"
ZIB = ROOT / "v9_deep_structure" / "zibrowius_tests"

sys.path.insert(0, str(AUDIT))
sys.path.insert(0, str(LEMMA_D))
sys.path.insert(0, str(CASE3B))
sys.path.insert(0, str(ZIB))

from test_general_slopes_and_B import build_in_pq
from verify_all_mor import compute_mor_exact_stable
from verify_exact_dichotomy import VW, vec2
from verify_lemma_B_and_det2 import check_curved_undirected
from verify_transverse_det2 import build_r_pq_fixed

from hunt_lemma_d import TanglePD, numerator_glue, pretzel_tangle, vtwist, vsum
from slopes import Q, measure, slopes_list
from test_zibrowius_suite import ZIB_TANGLES, parse_auto


def exact_u_dict(mod1, mod2, w, max_len=14):
    d1, a1 = check_curved_undirected("m1", *mod1, w)
    d2, a2 = check_curved_undirected("m2", *mod2, w)
    m1 = Fraction(min(a1.values()) + max(a1.values()), 2)
    m2 = Fraction(min(a2.values()) + max(a2.values()), 2)
    st, _, _ = compute_mor_exact_stable(*mod1, d1, a1, *mod2, d2, a2, max_len=max_len, alex_weights=w)
    out = defaultdict(int)
    shift = m1 - m2
    for (_dd2, awv), mult in st.items():
        out[Fraction(awv) + shift] += int(mult)
    return dict(out)


def check_halfwidth():
    print("=== PART 1: Half-width d_s(p/q) / |det(p/q, s)| (proving alpha_s > 0 or finding counterexample!) ===")
    w_H = (1, -1, -1, 1)  # v_w = (1, 0) = H
    vw = VW[w_H]

    print("\n  1a. Rational curve r(s) with v_s != v_w:")
    for s in [(1, 0), (1, 1), (-1, 2)]:
        rs = build_r_pq_fixed(*s)
        ratios = []
        for pq in [(1, 1), (-1, 1), (1, 2), (1, 3), (-1, 3), (2, 3), (1, 4), (3, 4), (2, 5)]:
            if pq == s or vec2(*pq) == vw:
                continue
            rpq = build_r_pq_fixed(*pq)
            ud = exact_u_dict(rpq, rs, w_H, max_len=10)
            det = abs(pq[0] * s[1] - pq[1] * s[0])
            hw = max(ud.keys())
            rk = sum(ud.values())
            ratios.append((det, hw, rk, f"{pq[0]}/{pq[1]}"))
        # Print slope/ratio summary
        print(f"    s={s[0]}/{s[1]} [v={vec2(*s)}]:")
        for det, hw, rk, lbl in ratios[:6]:
            print(f"      pq={lbl:>5s}: det={det:2d}, half_width={str(hw):>4s}, hw/det={float(hw/det):.3f}, rk={rk:2d}")
        # Check if hw == 0 ever happens!
        assert all(hw > 0 for _, hw, _, _ in ratios), f"ZERO half-width for r({s})!"

    print("\n  1b. Irrational pair i_n(s; P) (+) i_n(s; Q) — BOTH v_s == v_w AND v_s != v_w:")
    for s in [(0, 1), (2, 1), (1, 0), (1, 1)]:
        vs_eq = (vec2(*s) == vw)
        for n in (1, 2):
            _, cP = build_in_pq(s[0], s[1], n, 0)
            _, cQ = build_in_pq(s[0], s[1], n, 1)
            print(f"    s={s[0]}/{s[1]} (vs==vw: {vs_eq}), n={n}:")
            zero_hw_count = 0
            total = 0
            for pq in [(1, 1), (-1, 1), (1, 2), (1, 3), (-1, 3), (3, 2), (1, 4), (2, 5)]:
                if pq == s or vec2(*pq) == vw:
                    continue
                rpq = build_r_pq_fixed(*pq)
                uP = exact_u_dict(rpq, cP, w_H, max_len=14)
                uQ = exact_u_dict(rpq, cQ, w_H, max_len=14)
                hw = max(max(uP.keys()), max(uQ.keys()))
                det = abs(pq[0] * s[1] - pq[1] * s[0])
                rk = sum(uP.values()) + sum(uQ.values())
                total += 1
                if hw == 0:
                    zero_hw_count += 1
                if pq in [(1, 1), (1, 2), (1, 3), (1, 4), (2, 5)]:
                    print(f"      pq={pq[0]:2d}/{pq[1]}: det={det:2d}, half_width={str(hw):>4s}, hw/det={float(hw/det):.3f}, rk_pair={rk:2d}")
            if zero_hw_count > 0:
                print(f"      [NOTE] {zero_hw_count}/{total} had half_width == 0!")


def hfk_full(L):
    L.simplify("global")
    info = L.knot_floer_homology()
    ranks = info["ranks"]
    ad = defaultdict(int)
    for (a, m), mult in ranks.items():
        ad[(a, m - a)] += mult
    return dict(ad), int(info["total_rank"])


def check_sym(ad):
    return all(ad.get((-a, d), 0) == m for (a, d), m in ad.items())


def check_real_tangles():
    print("\n=== PART 2: Real tangles (1-component knots AND 2-component links, p<0, p>0, q=0..5) ===")
    probes_path = ROOT / "v9_deep_structure" / "proof_attack_final" / "track_c_pure3b_check" / "probes.json"
    probes = json.loads(probes_path.read_text())["h_probes"]
    b3_probe = None
    for p in probes:
        if "B3[2, -1, -1, 2, 2, 1, -2]" in p["name"] or "B3[2,-1,-1,2,2,1,-2]" in p["name"]:
            b3_probe = (p["name"], TanglePD(p["tangle"][0], p["tangle"][1]))
            break

    tangles = [
        ("P(2,-3)", pretzel_tangle(2, -3)),
        ("P(2,-5)", pretzel_tangle(2, -5)),
        ("P(4,-3)", pretzel_tangle(4, -3)),
        ("P(2,-3)*v1 [D]", vsum(pretzel_tangle(2, -3), vtwist(1))),
        ("T_16n197566", parse_auto(*ZIB_TANGLES["T_16n197566"])),
        ("T_a", parse_auto(*ZIB_TANGLES["T_a"])),
    ]
    if b3_probe is not None:
        tangles.append(b3_probe)

    # Probe slopes covering p < 0, p > 0, and q in {1, 2, 3, 4, 5} (Q(a,b) requires a != 0, b != 0)
    probe_slopes = [
        (-1, 1), (1, 1), (-2, 1), (2, 1), (-3, 1), (3, 1),
        (-1, 2), (1, 2), (-3, 2), (3, 2),
        (-1, 3), (1, 3), (-2, 3), (2, 3),
        (-1, 4), (1, 4), (-3, 4), (3, 4),
        (-1, 5), (1, 5), (-2, 5), (2, 5),
    ]

    summary = []
    for name, T in tangles:
        m_class, _ = T.matching()
        n_knot = 0
        n_link = 0
        n_sym_knot = 0
        n_sym_link = 0
        link_errors = 0
        for p, q in probe_slopes:
            L = numerator_glue(Q(p, q), T)
            ncomp = len(L.link_components)
            try:
                ad, rk = hfk_full(L)
            except Exception as e:
                if ncomp == 2:
                    link_errors += 1
                    continue
                raise
            sym = check_sym(ad)
            fm = sum(a * mult for (a, _d), mult in ad.items())
            if ncomp == 1:
                n_knot += 1
                assert sym and fm == 0, f"{name} knot Q({p}/{q}) asymmetric! fm={fm}"
                n_sym_knot += 1
            elif ncomp == 2:
                n_link += 1
                if sym and fm == 0:
                    n_sym_link += 1
                else:
                    print(f"  [ASYM LINK] {name} link Q({p}/{q}): fm={fm}, ad={ad}")
        print(
            f"  {name:32s} [m={m_class}]: "
            f"knots={n_sym_knot}/{n_knot} sym (fm=0), "
            f"links={n_sym_link}/{n_link} sym (fm=0), "
            f"link_errs={link_errors}"
        )
        summary.append({
            "name": name,
            "matching": m_class,
            "knots_checked": n_knot,
            "knots_sym": n_sym_knot,
            "links_checked": n_link,
            "links_sym": n_sym_link,
            "link_errors": link_errors,
        })

    out = HERE / "real_tangle_c0_results.json"
    out.write_text(json.dumps(summary, indent=2))
    print(f"\nSaved summary to {out.name}")


def main():
    check_halfwidth()
    check_real_tangles()
    print("\nALL CHECKS COMPLETED.")


if __name__ == "__main__":
    main()
