"""Check exact A_w parity mod 2 for BOTH puncture pairs P={2,3} and P'={4,1}
across all three orientation classes v_w in {H, V, D}, and verify:
  1. For v_w = H (V x D, s = 0/1): V-tangles have a EVEN, D-tangles have b ODD (relative to centered r).
  2. For v_w = V (H x D, s = 1/0): check which side is EVEN and which side is ODD.
  3. For v_w = D (H x V, s = 1/1): check which side is EVEN and which side is ODD.
  4. For ALL three, check that (a, b) with opposite parity gives D(u)/Vt in Z[t^{+-1}]
     and compute exact mult(t+1) for M=N=1 and M=N=2!
"""
from __future__ import annotations

import sys
from pathlib import Path

import sympy as sp

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[3]
AUDIT = ROOT / "v9_deep_structure" / "counterexamples_and_audit"
sys.path.insert(0, str(AUDIT))

from test_general_slopes_and_B import build_in_pq
from verify_all_mor import compute_mor_exact_stable
from verify_lemma_B_and_det2 import check_curved_undirected
from verify_transverse_det2 import build_r_pq_fixed

u = sp.Symbol("u", positive=True)
t = sp.Symbol("t")
Vt = u + u**-1


def centered_id_par(name, c, w):
    d, a = check_curved_undirected(name, *c, w)
    m = (min(a.values()) + max(a.values())) / 2.0
    by_id = {}
    for g, aw in a.items():
        by_id.setdefault(c[0][g], set()).add(int(round(aw - m)) % 2)
    return d, a, m, {k: sorted(v) for k, v in sorted(by_id.items())}


def pair_par(c1, d1, a1, c2, d2, a2, w):
    st, df, _ = compute_mor_exact_stable(*c1, d1, a1, *c2, d2, a2, max_len=10, alex_weights=w)
    assert all(dd2 >= 8 for dd2, _ in df)
    m1 = (min(a1.values()) + max(a1.values())) / 2.0
    m2 = (min(a2.values()) + max(a2.values())) / 2.0
    return sorted({int(round(aw - (m2 - m1))) % 2 for (_, aw), cnt in st.items() if cnt != 0})


def main():
    names = ["a", "b", "c", "d"]
    configs = [
        ("v_w=H (VxD, s=0/1)", (1, -1, -1, 1), (0, 1), (1, 0), (1, 1)),
        ("v_w=V (HxD, s=1/0)", (1, 1, -1, -1), (1, 0), (0, 1), (1, 1)),
        ("v_w=D (HxV, s=1/1)", (1, -1, 1, -1), (1, 1), (0, 1), (1, 0)),
    ]
    for title, w, s, c1_slope, c2_slope in configs:
        print(f"=== {title} ===")
        r1 = build_r_pq_fixed(*c1_slope)
        r2 = build_r_pq_fixed(*c2_slope)
        d_r1, a_r1, _, p_r1 = centered_id_par("r1", r1, w)
        d_r2, a_r2, _, p_r2 = centered_id_par("r2", r2, w)
        print(f"  r{c1_slope[0]}/{c1_slope[1]}: { {names[k]: v for k, v in p_r1.items()} }")
        print(f"  r{c2_slope[0]}/{c2_slope[1]}: { {names[k]: v for k, v in p_r2.items()} }")
        for p_idx in (0, 1):
            _, ip = build_in_pq(*s, 1, p_idx)
            d_ip, a_ip, _, p_ip = centered_id_par(f"i1_P{p_idx}", ip, w)
            print(f"  i_1({s[0]}/{s[1]}; P{p_idx}): { {names[k]: v for k, v in p_ip.items()} }")
            par_r1_r2 = pair_par(r1, d_r1, a_r1, r2, d_r2, a_r2, w)
            par_r2_i = pair_par(r2, d_r2, a_r2, ip, d_ip, a_ip, w)
            par_r1_i = pair_par(r1, d_r1, a_r1, ip, d_ip, a_ip, w)
            print(f"    HF(r1,r2) mod2={par_r1_r2} | HF(r2,i_1) mod2={par_r2_i} (T1 shift={'EVEN' if par_r2_i==par_r1_r2 else 'ODD'}) "
                  f"| HF(r1,i_1) mod2={par_r1_i} (T2 shift={'EVEN' if par_r1_i==par_r1_r2 else 'ODD'})")
            assert par_r1_r2 == [1]
        print()

    print("=== Exact D_HFK(t) = D(u)/Vt for (a=2 EVEN, b=1 ODD) ===")
    # Check M=N=1 and M=N=2
    def chi(n):
        return sum(u ** (2 * (n - 1 - 2 * k)) for k in range(n))
    def F_nm(n, m):
        return sum(u ** (2 * (n + m - 1 - 2 * k)) for k in range(min(n, m)))
    def S_nm(n, m):
        return F_nm(n, m) + F_nm(n, m).subs(u, u**-1)

    for M, N in [(1, 1), (2, 2), (2, 3)]:
        if M == 1 and N == 1:
            br = F_nm(1, 1) - F_nm(1, 1).subs(u, u**-1)
        else:
            br = sp.expand(S_nm(M, N) - chi(N) * S_nm(M, 1) - chi(M) * S_nm(1, N) + chi(M) * chi(N) * S_nm(1, 1))
        D_u = sp.expand((u**2 - u**-2) * (u**1 - u**-1) * Vt**2 * br)
        D_hfk = sp.cancel(D_u / Vt).subs(u, sp.sqrt(t))
        print(f"  M={M}, N={N} (a=2, b=1): D_HFK(t) = {sp.factor(D_hfk)}")


if __name__ == "__main__":
    main()
