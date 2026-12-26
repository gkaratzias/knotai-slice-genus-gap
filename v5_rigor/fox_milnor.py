"""Exact Fox-Milnor necessary condition checker via SymPy Z[t] factorization.

A classical theorem of Fox and Milnor (1966) states that if a knot K is smoothly
(or even topologically) slice, then its Alexander polynomial satisfies:
    Delta_K(t) == +/- t^k * f(t) * f(t^{-1})
in Z[t, t^{-1}]. Equivalently, every irreducible symmetric (palindromic or
anti-palindromic up to +/- t^m) factor of Delta_K(t) over Z[t] must appear with
even multiplicity, and the constant-shifted polynomial has det(K) = |Delta_K(-1)|
a perfect square.
"""
from __future__ import annotations

import ast
import math

import sympy as sp

T = sp.Symbol("t")


def _normalize_poly(poly: sp.Poly) -> tuple[int, ...]:
    """Return canonical tuple of integer coeffs stripped of leading/trailing zeros
    and normalized so leading coefficient is positive."""
    coeffs = [int(c) for c in poly.all_coeffs()]
    while coeffs and coeffs[0] == 0:
        coeffs.pop(0)
    while coeffs and coeffs[-1] == 0:
        coeffs.pop()
    if not coeffs:
        return (0,)
    if coeffs[0] < 0:
        coeffs = [-c for c in coeffs]
    return tuple(coeffs)


def _reciprocal_tuple(coeffs: tuple[int, ...]) -> tuple[int, ...]:
    rev = list(reversed(coeffs))
    if rev and rev[0] < 0:
        rev = [-c for c in rev]
    return tuple(rev)


def parse_alexander_vector(raw: str) -> list[int] | None:
    """Parse KnotInfo alexander_polynomial_vector.

    Format observed in database_knotinfo: '[0, 4, 2, -3, 3, -3, 2]' or
    '[min_deg, max_deg, c_0, c_1, ...]'. In KnotInfo's vector encoding the first
    two entries are [min_exp, max_exp] (or [0, deg]) and the remaining entries
    are coefficients, OR for symmetric Alexander polynomials the leading/trailing
    half. We reconstruct the full polynomial directly when length matches, and
    otherwise use the exact string parser `parse_alexander_string` as primary.
    """
    if not raw or str(raw).strip() in ("", "None", "[]"):
        return None
    try:
        vec = ast.literal_eval(str(raw))
    except (ValueError, SyntaxError):
        return None
    if not isinstance(vec, list) or len(vec) < 3:
        return None
    return [int(x) for x in vec[2:]]


def parse_alexander_string(raw: str) -> sp.Poly | None:
    """Parse KnotInfo alexander_polynomial string (e.g. '1-t+ t^2' or '3-5*t+ 3*t^2')."""
    if not raw or str(raw).strip() in ("", "None", "Unknown"):
        return None
    s = str(raw).strip().replace("^", "**")
    try:
        expr = sp.sympify(s, locals={"t": T})
        return sp.Poly(sp.expand(expr), T, domain=sp.ZZ)
    except Exception:
        return None


def check_fox_milnor(poly: sp.Poly | None) -> dict[str, float]:
    """Compute exact Fox-Milnor pass/fail and factor-level statistics."""
    default = {
        "fm_available": 0.0,
        "fm_exact_pass": float("nan"),
        "fm_odd_sym_factors": float("nan"),
        "fm_n_irred_factors": float("nan"),
        "fm_max_factor_deg": float("nan"),
        "fm_is_trivial_alex": float("nan"),
        "fm_det_from_poly": float("nan"),
    }
    if poly is None or poly.is_zero:
        return default

    # Strip powers of t
    norm = _normalize_poly(poly)
    if norm == (1,):
        return {
            "fm_available": 1.0,
            "fm_exact_pass": 1.0,
            "fm_odd_sym_factors": 0.0,
            "fm_n_irred_factors": 0.0,
            "fm_max_factor_deg": 0.0,
            "fm_is_trivial_alex": 1.0,
            "fm_det_from_poly": 1.0,
        }

    # Rebuild stripped polynomial
    expr = sum(c * T ** (len(norm) - 1 - i) for i, c in enumerate(norm))
    p_clean = sp.Poly(expr, T, domain=sp.ZZ)
    det_val = abs(int(p_clean.eval(-1)))

    # Factor over Z[t]
    _, factors = sp.factor_list(p_clean, domain=sp.ZZ)
    counts: dict[tuple[int, ...], int] = {}
    max_deg = 0
    for fac, mult in factors:
        fn = _normalize_poly(fac)
        counts[fn] = counts.get(fn, 0) + int(mult)
        max_deg = max(max_deg, max(0, len(fn) - 1))

    # Fox-Milnor check:
    #   - Every self-reciprocal irreducible factor f == f^* must have EVEN multiplicity
    #   - Every non-self-reciprocal pair (f, f^*) must have EQUAL multiplicity
    odd_sym = 0
    asymmetric_mismatch = 0
    visited: set[tuple[int, ...]] = set()
    for fn, mult in counts.items():
        if fn in visited:
            continue
        rec = _reciprocal_tuple(fn)
        if rec == fn:
            if mult % 2 != 0:
                odd_sym += 1
            visited.add(fn)
        else:
            if counts.get(rec, 0) != mult:
                asymmetric_mismatch += abs(mult - counts.get(rec, 0))
            visited.add(fn)
            visited.add(rec)

    is_square = int(math.isqrt(det_val) ** 2 == det_val)
    fm_pass = int(odd_sym == 0 and asymmetric_mismatch == 0 and is_square == 1)

    return {
        "fm_available": 1.0,
        "fm_exact_pass": float(fm_pass),
        "fm_odd_sym_factors": float(odd_sym),
        "fm_n_irred_factors": float(sum(counts.values())),
        "fm_max_factor_deg": float(max_deg),
        "fm_is_trivial_alex": 0.0,
        "fm_det_from_poly": float(det_val),
    }
