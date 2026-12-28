"""Compute the EXACT Poincaré-Euler series chi(t, u) = sum_{el} t^{d2/2} * u^{aw}
of Mor(r(p/q), b_1) and Mor(r(p/q), d_1) as a rational function of (t, u),
and take the EXACT limit t -> -1!
Because H_*(Mor(r(p/q), b_1)) is finite-dimensional and supported in d2 = 2:
  lim_{t -> -1} chi(t, u) == - HF(r(p/q), b_1) == -Vt^2 * D_{p/q}(u)!!
AND notice: chi(t, u) is a LINEAR function of the idempotent polynomials
  A_{p/q}(u), B_{p/q}(u), C_{p/q}(u), D_{p/q}(u) of r(p/q)!!
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import sympy as sp

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[3]
AUDIT = ROOT / "v9_deep_structure" / "counterexamples_and_audit"
sys.path.insert(0, str(AUDIT))

from test_zibrowius_pairing import alg_alex, alg_dst, alg_elem, build_bn, build_dn
from verify_lemma_B_and_det2 import check_curved_undirected

t = sp.Symbol("t")
u = sp.Symbol("u", positive=True)
Vt = u + u**-1
w_H = (1, -1, -1, 1)
IDEM = {0: "a", 1: "b", 2: "c", 3: "d"}


def hom_char_matrix(idems_T, d2_T, aw_T, mT):
    """Return 4x4 matrix M[i][j](t, u) = sum_{y in T with idm=j} sum_{el: i -> j} t^{(d2_T[y]-d2_i+L)/2} * u^{aw_T[y]-mT+w_H(el)}.
    Here d2_i = 1 for i in {a(0), c(2)}, d2_i = 0 for i in {b(1), d(3)}.
    Because p^4 and q^4 both have L=4 (t^2) and w_H=0, sum over all L>=0 is
    exact geometric series: (sum_{L=0..3} ...) / (1 - t^2)!
    """
    d2_src = {0: 1, 1: 0, 2: 1, 3: 0}
    res = {}
    for i in range(4):
        s = sp.Integer(0)
        for y, idy in enumerate(idems_T):
            aw_y = aw_T[y] - mT
            d2_y = d2_T[y]
            # e_i (L=0)
            if i == idy:
                s += t ** ((d2_y - d2_src[i]) // 2) * u ** int(round(aw_y))
            # p and q chains for L >= 1: group by L = 1, 2, 3, 4 mod 4!
            for typ in ("p", "q"):
                for L in range(1, 5):
                    el = alg_elem(i, typ, L)
                    if alg_dst(el) == idy:
                        ea = alg_alex(el)
                        dw = sum(ea[k] * w_H[k] for k in range(4))
                        s += (t ** ((d2_y - d2_src[i] + L) // 2) * u ** int(round(aw_y + dw))) / (1 - t**2)
        res[i] = sp.cancel(s)
    return res


def main():
    for label, T_fn in [("b_1", lambda: build_bn(1)), ("d_1", lambda: build_dn(1))]:
        T = T_fn()
        d2_T, aw_T = check_curved_undirected(label, *T, w_H)
        mT = (min(aw_T.values()) + max(aw_T.values())) / 2.0
        M = hom_char_matrix(T[0], d2_T, aw_T, mT)
        print(f"\n=== EXACT Euler characteristic coefficients for Mor(x, {label}) as t -> -1 ===")
        for i in range(4):
            val = sp.simplify(M[i].subs(t, -1))
            print(f"  x = [{IDEM[i]}]:  chi(t, u) = {sp.factor(M[i])}")
            print(f"            lim_{{t->-1}} = {sp.expand(val)}")


if __name__ == "__main__":
    main()
