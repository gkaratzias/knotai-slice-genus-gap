"""Test the newly observed fixed-sign property of Q(t) = D(t) / ((t-1)^2 (t+1)^4)
across ALL 471 nonzero-D 14c non-alternating knot pairs with dg3 == 0
(matching volume, Alexander polynomial, total HFK rank, and Seifert genus).

Also checks:
  - mirror-aligned 2-variable Delta P(t, d) (d+1) divisibility
  - per-delta-slice mult(t+1) and fixed-sign quotient Q_d(t)
  - compares with the already verified 541/541 (<=14c dg3>0) and 760/760 (case3b_hunt)
"""
from __future__ import annotations

import collections
import json
import os
import sys
import time
from collections import Counter, defaultdict

import snappy

HERE = os.path.dirname(os.path.abspath(__file__))


def alex_from_hfk(ranks: dict) -> str:
    coeffs: dict[int, int] = {}
    for (a, m), rk in ranks.items():
        sgn = 1 if (m % 2 == 0) else -1
        coeffs[a] = coeffs.get(a, 0) + sgn * rk
    coeffs = {a: c for a, c in coeffs.items() if c != 0}
    if not coeffs:
        return "0"
    if coeffs[max(coeffs)] < 0:
        coeffs = {a: -c for a, c in coeffs.items()}
    return "|".join(f"{a}:{coeffs[a]}" for a in sorted(coeffs))


def poly_vec(by_a: dict[int, int]) -> list[int]:
    if not by_a:
        return []
    lo, hi = min(by_a), max(by_a)
    c = [by_a.get(a, 0) for a in range(lo, hi + 1)]
    while c and c[0] == 0:
        c.pop(0)
    while c and c[-1] == 0:
        c.pop()
    return c


def divide_once(vec: list[int], r: int) -> list[int]:
    nxt = []
    acc = 0
    for v in vec[:-1]:
        acc = acc * r + v
        nxt.append(acc)
    assert acc * r + vec[-1] == 0, f"Exact division by (t-{r}) failed: rem={acc*r+vec[-1]}"
    return nxt


def mult_at(vec: list[int], r: int) -> int:
    c = list(vec)
    k = 0
    while len(c) > 1:
        val = 0
        for v in c:
            val = val * r + v
        if val != 0:
            break
        c = divide_once(c, r)
        k += 1
    return k


def delta_counter(ranks: dict) -> Counter:
    """Return {(a, d): rk} with d = m - a."""
    out = Counter()
    for (a, m), rk in ranks.items():
        out[(a, m - a)] += rk
    return out


def mirror_ranks(ranks: dict) -> dict:
    """Mirror knot sends (a, m) -> (-a, -m) (hence delta = m - a -> -delta)."""
    return {(-a, -m): rk for (a, m), rk in ranks.items()}


def is_delta_invariant(ra: dict, rb: dict) -> bool:
    da = Counter()
    db = Counter()
    for (a, m), rk in ra.items():
        da[m - a] += rk
    for (a, m), rk in rb.items():
        db[m - a] += rk
    return da == db


def q_of_vec(vec: list[int]) -> tuple[list[int], int]:
    """Return (sign_normalized_Q, mult_t_plus_1) dividing by (t+1)^4 (t-1)^2."""
    km1 = mult_at(vec, -1)
    if km1 < 4:
        return [], km1
    kp1 = mult_at(vec, 1)
    if kp1 < 2:
        return [], km1
    q = list(vec)
    for _ in range(4):
        q = divide_once(q, -1)
    for _ in range(2):
        q = divide_once(q, 1)
    if q[0] < 0:
        q = [-v for v in q]
    return q, km1


def main():
    t0 = time.time()
    print("=== Checking Q(t) fixed-sign on 14c non-alternating knots (dg3 == 0) ===", flush=True)
    ht = snappy.HTLinkExteriors(knots=True, crossings=14, alternating=False)
    buckets: dict[int, list[tuple[str, float]]] = defaultdict(list)
    n_knots = 0
    for M in ht:
        if M.num_cusps() != 1:
            continue
        n_knots += 1
        try:
            v = float(M.volume())
            if v > 0.1:
                buckets[round(v * 1e4)].append((M.name(), v))
        except Exception:
            continue
    print(f"Indexed {n_knots} 14c knots in {time.time() - t0:.1f}s", flush=True)

    hfk_cache = {}
    checked = 0
    nonzero = 0
    aligned_direct = 0
    aligned_mirror = 0
    not_delta_inv = 0
    q_fixed = 0
    q_sign_change = []
    q_even = 0
    q_pal = 0
    q_counter = Counter()
    sum_mult = Counter()
    slice_mult = Counter()
    slice_q_fixed = 0
    slice_q_total = 0
    slice_sign_change = []

    for g in buckets.values():
        if len(g) < 2:
            continue
        tight = set()
        for i in range(len(g)):
            for j in range(i + 1, len(g)):
                if abs(g[i][1] - g[j][1]) < 1e-6:
                    tight.add(g[i][0])
                    tight.add(g[j][0])
        if len(tight) < 2:
            continue
        for nm in tight:
            if nm not in hfk_cache:
                try:
                    h = snappy.Link(nm).knot_floer_homology()
                    rk = {(int(a), int(m)): int(v) for (a, m), v in h["ranks"].items()}
                    hfk_cache[nm] = (int(h["total_rank"]), alex_from_hfk(rk), rk, int(h["seifert_genus"]))
                except Exception:
                    hfk_cache[nm] = (-1, "", {}, -1)
        names = [nm for nm in tight if hfk_cache[nm][0] > 0]
        for i in range(len(names)):
            for j in range(i + 1, len(names)):
                na, nb = names[i], names[j]
                rka, alexa, ra, ga = hfk_cache[na]
                rkb, alexb, rb, gb = hfk_cache[nb]
                if rka != rkb or alexa != alexb or ga != gb:
                    continue
                checked += 1
                # Align chirality using Zibrowius delta-invariance
                if is_delta_invariant(ra, rb):
                    rb_use = rb
                    aligned_direct += 1
                elif is_delta_invariant(ra, mirror_ranks(rb)):
                    rb_use = mirror_ranks(rb)
                    aligned_mirror += 1
                else:
                    rb_use = rb
                    not_delta_inv += 1

                by_a = Counter()
                by_d = defaultdict(Counter)
                for (a, m), v in ra.items():
                    by_a[a] += v
                    by_d[m - a][a] += v
                for (a, m), v in rb_use.items():
                    by_a[a] -= v
                    by_d[m - a][a] -= v

                dv = poly_vec(by_a)
                if not dv:
                    continue
                nonzero += 1
                q, km1 = q_of_vec(dv)
                sum_mult[km1] += 1
                if q:
                    is_fixed = all(v >= 0 for v in q)
                    if is_fixed:
                        q_fixed += 1
                    elif len(q_sign_change) < 10:
                        q_sign_change.append({"pair": [na, nb], "mult": km1, "Q": q, "D": dv})
                    if all(v % 2 == 0 for v in q):
                        q_even += 1
                    if q == q[::-1]:
                        q_pal += 1
                    q_counter[tuple(q)] += 1

                # Per delta-slice check
                for d, cnt in sorted(by_d.items()):
                    cv = poly_vec(cnt)
                    if not cv:
                        continue
                    slice_q_total += 1
                    qs, kms = q_of_vec(cv)
                    slice_mult[kms] += 1
                    if qs and all(v >= 0 for v in qs):
                        slice_q_fixed += 1
                    elif len(slice_sign_change) < 10:
                        slice_sign_change.append({"pair": [na, nb], "delta": d, "mult": kms, "Q": qs})

    elapsed = round(time.time() - t0, 1)
    out = {
        "n_knots_14c": n_knots,
        "checked_dg3_zero": checked,
        "nonzero_D": nonzero,
        "aligned_direct": aligned_direct,
        "aligned_mirror": aligned_mirror,
        "not_delta_invariant": not_delta_inv,
        "summed_D_mult_t_plus_1": dict(sorted(sum_mult.items())),
        "Q_all_even": q_even,
        "Q_palindromic": q_pal,
        "Q_fixed_sign": q_fixed,
        "Q_sign_change_count": nonzero - q_fixed,
        "Q_sign_change_sample": q_sign_change,
        "Q_distinct_count": len(q_counter),
        "Q_top_15": [{"Q": list(k), "count": v} for k, v in q_counter.most_common(15)],
        "per_delta_slice_total": slice_q_total,
        "per_delta_slice_mult_t_plus_1": dict(sorted(slice_mult.items())),
        "per_delta_slice_Q_fixed_sign": slice_q_fixed,
        "per_delta_slice_sign_change_sample": slice_sign_change,
        "elapsed_s": elapsed,
    }
    out_path = os.path.join(HERE, "q_fixed_sign_14c_dg3_zero.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)

    print(f"\n=== 14c dg3=0 Q(t) Fixed-Sign Check ({elapsed}s) ===")
    print(f"  checked={checked} nonzero_D={nonzero} (direct={aligned_direct}, mirror={aligned_mirror}, non_delta_inv={not_delta_inv})")
    print(f"  summed D mult(t+1): {dict(sorted(sum_mult.items()))}")
    print(f"  Q(t): even={q_even}/{nonzero}, pal={q_pal}/{nonzero}, fixed_sign={q_fixed}/{nonzero}, distinct={len(q_counter)}")
    print(f"  per-delta-slice: total={slice_q_total}, mult={dict(sorted(slice_mult.items()))}, Q_fixed_sign={slice_q_fixed}/{slice_q_total}")
    if q_sign_change:
        print("  SIGN-CHANGING Q(t) FOUND:")
        for s in q_sign_change[:5]:
            print("   ", s)
    if slice_sign_change:
        print("  SIGN-CHANGING PER-SLICE Q(t) FOUND:")
        for s in slice_sign_change[:5]:
            print("   ", s)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
