"""Pure-Python parsers turning KnotInfo rich invariants into numeric ML features.

Strictly avoids 4D/concordance leakage: only classical, algebraic, homology-cover
(torsion / Tristram-Levine signature function), polynomial, and hyperbolic features.
"""
from __future__ import annotations

import ast
import math


def is_perfect_square(n: int) -> int:
    if n < 0:
        return 0
    r = math.isqrt(n)
    return int(r * r == n)


def prime_odd_exp_count(n: int) -> int:
    """Number of distinct primes dividing n with odd exponent (0 iff n is a square)."""
    if n <= 1:
        return 0
    odd = 0
    d = 2
    x = abs(n)
    while d * d <= x:
        exp = 0
        while x % d == 0:
            x //= d
            exp += 1
        if exp % 2 == 1:
            odd += 1
        d += 1 if d == 2 else 2
    if x > 1:
        odd += 1
    return odd


def parse_signature_function(raw: str) -> dict[str, float]:
    """Extract summary statistics from KnotInfo's Tristram-Levine signature_function.

    Format example: '[[0.3333333333, [0, -1, -2], 1]]'
    Each entry is [jump_angle_t_in_0_1, [sig_left, sig_at_t, sig_right], multiplicity].
    """
    out = {
        "sigfn_max_abs": 0.0,
        "sigfn_max_abs_half": 0.0,
        "sigfn_num_jumps": 0.0,
        "sigfn_first_jump": 1.0,
        "sigfn_last_jump": 0.0,
        "sigfn_mean_abs_jump_pos": 0.0,
    }
    if not raw or str(raw).strip() in ("", "None", "[]"):
        return out
    try:
        entries = ast.literal_eval(str(raw))
    except (ValueError, SyntaxError):
        return out
    if not isinstance(entries, list) or not entries:
        return out

    angles: list[float] = []
    max_abs = 0.0
    for item in entries:
        if not isinstance(item, (list, tuple)) or len(item) < 2:
            continue
        try:
            angle = float(item[0])
            angles.append(angle)
            vals = item[1]
            if isinstance(vals, (list, tuple)):
                for v in vals:
                    max_abs = max(max_abs, abs(float(v)))
        except (ValueError, TypeError):
            continue

    if angles:
        out["sigfn_max_abs"] = max_abs
        out["sigfn_max_abs_half"] = max_abs / 2.0
        out["sigfn_num_jumps"] = float(len(angles))
        out["sigfn_first_jump"] = min(angles)
        out["sigfn_last_jump"] = max(angles)
        out["sigfn_mean_abs_jump_pos"] = sum(angles) / len(angles)
    return out


def parse_torsion_numbers(raw: str) -> dict[str, float]:
    """Extract homology torsion features for cyclic branched covers Sigma_n(K), n=2..5.

    Format example: '[[2,[13]], [3,[4,4]], [4,[13]], [5,[19,19]], ...]'
    Note: 0 indicates infinite Z summand (recorded via rank/has_inf flags).
    """
    out: dict[str, float] = {}
    for n in (2, 3, 4, 5):
        out[f"tor{n}_rank"] = 0.0
        out[f"tor{n}_log_order"] = 0.0
        out[f"tor{n}_is_square"] = 0.0
        out[f"tor{n}_odd_primes"] = 0.0
        out[f"tor{n}_has_zero"] = 0.0

    if not raw or str(raw).strip() in ("", "None", "[]"):
        return out
    try:
        entries = ast.literal_eval(str(raw))
    except (ValueError, SyntaxError):
        return out
    if not isinstance(entries, list):
        return out

    for item in entries:
        if not isinstance(item, (list, tuple)) or len(item) != 2:
            continue
        try:
            n = int(item[0])
        except (ValueError, TypeError):
            continue
        if n not in (2, 3, 4, 5):
            continue
        factors = item[1]
        if not isinstance(factors, (list, tuple)):
            continue
        out[f"tor{n}_rank"] = float(len(factors))
        prod = 1
        has_zero = 0
        for f in factors:
            try:
                fi = abs(int(f))
            except (ValueError, TypeError):
                continue
            if fi == 0:
                has_zero = 1
            elif fi > 0:
                prod *= fi
        out[f"tor{n}_has_zero"] = float(has_zero)
        out[f"tor{n}_log_order"] = math.log1p(prod) if not has_zero else 0.0
        out[f"tor{n}_is_square"] = float(is_perfect_square(prod)) if not has_zero else 0.0
        out[f"tor{n}_odd_primes"] = float(prime_odd_exp_count(prod)) if not has_zero else -1.0
    return out


def parse_poly_vector(raw: str, prefix: str, has_min_max_deg: bool = True) -> dict[str, float]:
    """Parse KnotInfo polynomial vector into compact, scale-aware algebraic features.

    Format for Alexander/Jones/Conway vectors in database_knotinfo:
      - Alexander: '[min_deg, max_deg, c_0, c_1, ...]'
      - Jones:     '[min_deg, max_deg, c_0, c_1, ...]'
      - Conway:    '[c_0, c_1, ...]' (typically coefficients starting at z^0)
    """
    keys = [
        f"{prefix}_span",
        f"{prefix}_l1",
        f"{prefix}_log_l1",
        f"{prefix}_l2",
        f"{prefix}_max_abs",
        f"{prefix}_nnz_frac",
        f"{prefix}_alt_sign_frac",
        f"{prefix}_lead_abs",
        f"{prefix}_const_abs",
    ]
    out = {k: float("nan") for k in keys}
    if not raw or str(raw).strip() in ("", "None", "[]"):
        return out
    try:
        vec = ast.literal_eval(str(raw))
    except (ValueError, SyntaxError):
        return out
    if not isinstance(vec, list) or len(vec) < 2:
        return out

    try:
        if has_min_max_deg and len(vec) >= 3:
            min_deg = float(vec[0])
            max_deg = float(vec[1])
            coeffs = [float(x) for x in vec[2:]]
            span = max_deg - min_deg
        else:
            coeffs = [float(x) for x in vec]
            span = float(len(coeffs) - 1)
    except (ValueError, TypeError):
        return out

    if not coeffs:
        return out
    abs_c = [abs(c) for c in coeffs]
    l1 = sum(abs_c)
    l2 = math.sqrt(sum(c * c for c in coeffs))
    nnz = sum(1 for a in abs_c if a > 0)
    sign_flips = 0
    pairs = 0
    for i in range(len(coeffs) - 1):
        if coeffs[i] != 0 and coeffs[i + 1] != 0:
            pairs += 1
            if (coeffs[i] > 0) != (coeffs[i + 1] > 0):
                sign_flips += 1

    out[f"{prefix}_span"] = span
    out[f"{prefix}_l1"] = l1
    out[f"{prefix}_log_l1"] = math.log1p(l1)
    out[f"{prefix}_l2"] = l2
    out[f"{prefix}_max_abs"] = max(abs_c)
    out[f"{prefix}_nnz_frac"] = nnz / len(coeffs)
    out[f"{prefix}_alt_sign_frac"] = (sign_flips / pairs) if pairs > 0 else 0.0
    out[f"{prefix}_lead_abs"] = abs(coeffs[-1])
    out[f"{prefix}_const_abs"] = abs(coeffs[0])
    return out
