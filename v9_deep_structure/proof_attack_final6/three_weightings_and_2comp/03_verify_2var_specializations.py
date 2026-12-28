"""Fast post-check on real_tangles_3classes_results.json:
Verify on all 52 real 2-component link closures that:
  1. Both exact 1-variable specializations Delta_L(t, t) and Delta_L(t, t^{-1})
     of the 2-variable Fox-calculus Alexander polynomial Delta_L(t1, t2) are
     palindromic (Delta(t) = ± t^k Delta(t^{-1})), giving exact c_0 = 0 after
     canonical centering!
  2. Note: since link_fox_2var picks a primitive Z-basis of H_1(S^3 \ L) = Z^2
     (not necessarily the standard meridian basis), Torres symmetry
     Delta(t1, t2) = ± t1^a t2^b Delta(t1^{-1}, t2^{-1}) is GL(2, Z)-invariant,
     so Delta(t^p, t^q) is palindromic for ALL (p, q) in Z^2! We check
     (1, 1), (1, -1), (1, 0), and (0, 1).
  3. Cross-check Delta_1var(t) (Seifert matrix, exact Euler char of HFL collapsed
     along the default orientation) is palindromic with exact sign -1 (as required
     by Delta_L(t) = (t-1) * Delta_L(t, t) for 2-component links!).
"""
from __future__ import annotations

import json
from fractions import Fraction
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
DATA = json.loads((HERE / "real_tangles_3classes_results.json").read_text())

t, t1, t2 = sp.symbols("t t1 t2")


def laurent_1var_terms(expr) -> dict[int, int]:
    e = sp.expand(expr)
    if e == 0:
        return {}
    terms: dict[int, int] = {}
    for term in sp.Add.make_args(e):
        coeff = 1
        deg = 0
        for fac in sp.Mul.make_args(term):
            if fac == t:
                deg += 1
            elif isinstance(fac, sp.Pow):
                base, exp = fac.as_base_exp()
                if base == t:
                    deg += int(exp)
                else:
                    coeff *= fac
            else:
                coeff *= fac
        terms[deg] = terms.get(deg, 0) + int(coeff)
    return {d: c for d, c in terms.items() if c != 0}


def check_pal(terms: dict[int, int]) -> tuple[bool, int, Fraction]:
    if not terms:
        return True, 0, Fraction(0)
    lo, hi = min(terms), max(terms)
    s = lo + hi
    for sign in (1, -1):
        if all(terms.get(s - d, 0) == sign * c for d, c in terms.items()):
            return True, sign, Fraction(s, 2)
    return False, 0, Fraction(s, 2)


def main():
    n_links = 0
    n_1var_odd_sign = 0
    spec_ok = {(1, 1): 0, (1, -1): 0, (1, 0): 0, (0, 1): 0}
    n_1var_zero = 0

    for entry in DATA:
        for row in entry["links"]:
            n_links += 1
            e1 = sp.sympify(row["alex_1var"], locals={"t": t})
            t1v = laurent_1var_terms(e1)
            ok1, sgn1, _ = check_pal(t1v)
            assert ok1, f"1-var not pal: {entry['name']} {row['pq']}"
            if not t1v:
                n_1var_zero += 1
            elif sgn1 == -1:
                n_1var_odd_sign += 1
            # For 2-component links, Delta_L^{1var}(t) is ALWAYS antisymmetric (sign = -1)
            # when nonzero!
            assert (not t1v) or sgn1 == -1, f"Expected sign -1 for 2-comp link {entry['name']} {row['pq']}, got {sgn1}"

            e2 = sp.sympify(row["alex_2var"], locals={"t1": t1, "t2": t2})
            for a, b in spec_ok:
                sub = e2.subs({t1: t**a, t2: t**b})
                ts = laurent_1var_terms(sub)
                ok, sgn, ctr = check_pal(ts)
                assert ok, f"Spec ({a},{b}) not pal: {entry['name']} {row['pq']}: {sub}"
                spec_ok[(a, b)] += 1

    print(f"Total 2-component link closures checked: {n_links}/{n_links}")
    print(f"1-var Seifert Delta_L(t) antisymmetric (sign=-1): {n_1var_odd_sign}/{n_links - n_1var_zero} nonzero (zero: {n_1var_zero})")
    for (a, b), cnt in spec_ok.items():
        print(f"2-var Fox specialization (t1, t2) = (t^{a}, t^{b}) palindromic: {cnt}/{n_links}")
    print("\nALL ASSERTIONS PASSED.")


if __name__ == "__main__":
    main()
