"""Test the Rational Closure Theorem (forced vanishing of f_{s,n}(u) - f_{s,n}(u^{-1})
for all curves of slope s with v_s = v_w in ANY real 4-ended tangle!).

Key idea:
  For any real 4-ended tangle T and any rational tangle Q(p/q) such that N(Q(p/q) + T)
  is a knot, Q(p/q) is invariant under ALL three Conway mutations R_x, R_y, R_z.
  Hence N(Q(p/q) + T) and N(Q(p/q) + mut_k(T)) are isotopic knots, so:
      HF(r(p/q), HFT(T))  ==  HF(r(p/q), mut_k(HFT(T)))   (bigraded!).

  Fix w = (1, -1, 1, -1) so v_w = (1, 1) = D.
  For any curve i_n(s; P) of T with v_s = v_w (i.e. s in D-class: p, q both odd),
  let Delta_{p/q}(s, n; u) = HF(r(p/q), i_n(s; P)) - HF(r(p/q), i_n(s; P')).
  This script computes the EXACT Delta_{p/q}(s, n; u) in A^partial over F_2!
"""
from __future__ import annotations

import sys
from pathlib import Path

import sympy as sp

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[2]
AUDIT = ROOT / "v9_deep_structure" / "counterexamples_and_audit"
sys.path.insert(0, str(AUDIT))

from verify_transverse_det2 import build_r_pq_fixed
from test_general_slopes_and_B import build_in_pq
from verify_all_mor import compute_mor_exact_stable
from verify_lemma_B_and_det2 import check_curved_undirected

u = sp.Symbol("u")
Vt = u + u**-1


def centered_diff(cR, dR, aR, cP, dP, aP, cQ, dQ, aQ, w, max_len=10):
    stP, dfP, _ = compute_mor_exact_stable(*cR, dR, aR, *cP, dP, aP, max_len=max_len, alex_weights=w)
    stQ, dfQ, _ = compute_mor_exact_stable(*cR, dR, aR, *cQ, dQ, aQ, max_len=max_len, alex_weights=w)
    assert all(dd2 >= max_len - 2 for dd2, _ in dfP), f"dfP={dfP}"
    assert all(dd2 >= max_len - 2 for dd2, _ in dfQ), f"dfQ={dfQ}"
    mR = (min(aR.values()) + max(aR.values())) / 2.0
    mP = (min(aP.values()) + max(aP.values())) / 2.0
    mQ = (min(aQ.values()) + max(aQ.values())) / 2.0

    def to_sym(st, m2):
        out = {}
        for (dd2, aw), cnt in st.items():
            if cnt == 0:
                continue
            d = dd2 / 2.0
            a = aw - (m2 - mR)
            out[d] = out.get(d, sp.Integer(0)) + sp.Integer(cnt) * u ** sp.Rational(a).limit_denominator(2)
        return {d: sp.expand(v) for d, v in out.items()}

    sP, sQ = to_sym(stP, mP), to_sym(stQ, mQ)
    assert set(sP.keys()) == set(sQ.keys()), f"delta mismatch: {sP.keys()} vs {sQ.keys()}"
    d0 = next(iter(sP.keys()))
    fP, fQ = sP[d0], sQ[d0]
    diff = sp.expand(fP - fQ)
    # Check if fP(u) == fQ(u^-1)
    conj_ok = sp.expand(fP - fQ.subs(u, u**-1)) == 0
    return d0, fP, fQ, diff, conj_ok


def main():
    w = (1, -1, 1, -1)  # v_w = (1, 1) = D
    # Build r(p/q) for H and V slopes (v != v_w)
    r_slopes = [(0, 1), (1, 0), (2, 1), (-2, 1), (1, 2), (-1, 2)]
    r_mods = {}
    for p, q in r_slopes:
        cR = build_r_pq_fixed(p, q)
        dR, aR = check_curved_undirected(f"r({p}/{q})", *cR, w)
        r_mods[(p, q)] = (cR, dR, aR)

    # D-class slopes s (v_s = (1, 1) = v_w)
    s_list = [(1, 1, 1), (-1, 1, 1), (3, 1, 1), (1, 1, 2), (1, 3, 1)]
    print("=== Exact Delta_{p/q}(s, n; u) = [HF(r(p/q), i_n(s; P)) - HF(r(p/q), i_n(s; P'))] / V_t^2 ===")
    print(f"  w = {w} (v_w = D = (1,1))\n")
    hdr = f"{'(s, n)':12s} | " + " | ".join(f"{f'{p}/{q}':>18s}" for p, q in r_slopes)
    print(hdr)
    print("-" * len(hdr))
    rows = {}
    for sp_, sq_, n in s_list:
        pP, cP = build_in_pq(sp_, sq_, n, 0)
        pQ, cQ = build_in_pq(sp_, sq_, n, 1)
        dP, aP = check_curved_undirected(f"i_{n}({sp_}/{sq_};{pP})", *cP, w)
        dQ, aQ = check_curved_undirected(f"i_{n}({sp_}/{sq_};{pQ})", *cQ, w)
        row_strs = []
        row_exprs = []
        for p, q in r_slopes:
            cR, dR, aR = r_mods[(p, q)]
            d0, fP, fQ, diff, conj_ok = centered_diff(cR, dR, aR, cP, dP, aP, cQ, dQ, aQ, w, max_len=10)
            if not conj_ok:
                print(f"  NOTE non-conj for r({p}/{q}) vs i_{n}({sp_}/{sq_}): fP={fP} | fQ={fQ}")
            quot = sp.simplify(diff / Vt**2)
            # Also check sign/delta
            row_exprs.append((d0, quot))
            s_q = str(quot).replace("**", "^").replace(" ", "")
            row_strs.append(f"d={d0:g}:{s_q}" if quot != 0 else "0")
        rows[(sp_, sq_, n)] = row_exprs
        print(f"{f'{sp_}/{sq_}, n={n}':12s} | " + " | ".join(f"{x:>18s}" for x in row_strs))

    print("\n=== Check if EVERY Delta_{p/q}(s, n; u) is nonzero and distinct as a function of p/q! ===")
    # Evaluate determinant |p*sq_ - q*sp_| vs Delta_{p/q}(s, n; u)!
    print("  Checking formula Delta_{p/q}(s, n) vs determinant det = |p*sq - q*sp|:")
    for (sp_, sq_, n), exprs in rows.items():
        items = []
        for (p, q), (d0, quot) in zip(r_slopes, exprs):
            det = abs(p * sq_ - q * sp_)
            items.append(f"({p}/{q},det={det}): {str(quot).replace('**','^').replace(' ','')}")
        print(f"  i_{n}({sp_}/{sq_}): " + "  ;  ".join(items))

    # Crucial check: for s = 1/1, n = 1, compute r(p/q) for p/q = (2k)/(1) for k = 0, 1, 2
    # to see the EXACT pattern in det!
    print("\n=== Pattern check: i_1(1/1) vs r(p/1) for p = 0, 2, 4, -2, -4 ===")
    pP, cP = build_in_pq(1, 1, 1, 0)
    pQ, cQ = build_in_pq(1, 1, 1, 1)
    dP, aP = check_curved_undirected("i_1(1/1;P)", *cP, w)
    dQ, aQ = check_curved_undirected("i_1(1/1;Q)", *cQ, w)
    for p in (0, 2, -2, 4, -4):
        cR = build_r_pq_fixed(p, 1)
        dR, aR = check_curved_undirected(f"r({p}/1)", *cR, w)
        d0, fP, fQ, diff, conj_ok = centered_diff(cR, dR, aR, cP, dP, aP, cQ, dQ, aQ, w, max_len=10)
        quot = sp.simplify(diff / Vt**2)
        det = abs(p * 1 - 1 * 1)
        print(f"  r({p:2d}/1) (det={det}): delta={d0:g} | conj={conj_ok} | diff/Vt^2 = {quot}")

    print("\n=== Pattern check: i_1(1/1) vs i_1(1/1; Q) [Wait: check delta] ===")
    # Check matrix rank of the 5x6 Delta table (evaluated at a generic u, e.g. u = 2)
    M = sp.Matrix([[sp.simplify(q.subs(u, 2)) for (_, q) in rows[k]] for k in s_list])
    print(f"  Delta table evaluated at u=2, shape={M.shape}, rank={M.rank()}")
    assert M.rank() >= 1, "All Deltas are zero!"


if __name__ == "__main__":
    main()
