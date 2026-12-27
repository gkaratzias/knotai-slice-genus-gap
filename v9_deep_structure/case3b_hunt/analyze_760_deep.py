"""Deep 2-variable Delta P(t, d) and quotient Q(t) analysis of all 760 unique pairs
in v9_deep_structure/case3b_hunt/mutant_hits.jsonl.

Checks:
  1. Number of nonzero delta-slices per pair (#slices) and whether slices come in
     identical adjacent pairs (D_{d0} == D_{d0+1}) vs. more complex thickness>=2 patterns.
  2. (t+1)-multiplicity of EACH INDIVIDUAL delta-slice D_d(t) vs. the summed D(t).
     (This directly tests whether any individual slice has mult(t+1) < 4 and cancels
     in the sum!)
  3. Whether (t+1)^4 (t-1)^2 | D(t) and whether the quotient Q(t) = D(t) / ((t-1)^2 (t+1)^4)
     is always palindromic, even, and fixed-sign (all >=0 or all <=0).
  4. Whether (d + 1) | Delta P(t, d) (which follows from equal Alexander polynomial).
  5. Exact |Delta g3| and simplified crossing distributions.
"""
import collections
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
LEMMA_D = os.path.normpath(os.path.join(HERE, "..", "lemma_d_hunt"))
sys.path.insert(0, LEMMA_D)
sys.dont_write_bytecode = True

import test_possibility_b as P
from hunt_lemma_d import TanglePD, numerator_glue


def poly_vec(by_a):
    if not by_a:
        return []
    lo, hi = min(by_a), max(by_a)
    c = [by_a.get(a, 0) for a in range(lo, hi + 1)]
    while c and c[0] == 0:
        c.pop(0)
    while c and c[-1] == 0:
        c.pop()
    return c


def div_exact_vec(c, r):
    c = list(c)
    k = 0
    while len(c) > 1:
        val = 0
        for v in c:
            val = val * r + v
        if val != 0:
            break
        q = []
        acc = 0
        for v in c[:-1]:
            acc = acc * r + v
            q.append(acc)
        assert acc * r + c[-1] == 0
        c = q
        k += 1
    return k, c


def check_d_plus_1(diff):
    """Check if (d + 1) divides Delta P(t, d) in Z[t±1, d±1] (i.e. for each a, sum_d (-1)^d c_{a,d} == 0)."""
    by_a = collections.Counter()
    for (a, d), v in diff.items():
        # d may be integer or half-integer; shift relative to min(d)
        by_a[a] += v * (1 if int(round(d * 2)) % 4 == 0 else -1)
    # Better: use exact shift d - min_d assuming integer steps
    d_min = min(d for (_a, d) in diff)
    alt = collections.Counter()
    for (a, d), v in diff.items():
        step = d - d_min
        if abs(step - round(step)) > 1e-9:
            return False
        s = 1 if int(round(step)) % 2 == 0 else -1
        alt[a] += v * s
    return all(v == 0 for v in alt.values())


def main():
    with open(os.path.join(HERE, "mutant_hits.jsonl"), "r", encoding="utf-8") as f:
        hits = [json.loads(line) for line in f if line.strip()]
    uniq = {json.dumps([h["kind"], h["t1"][1:], h["t2"][1:]]): h for h in hits}

    n_slices_hist = collections.Counter()
    slice_mult_hist = collections.Counter()
    sum_mult_hist = collections.Counter()
    dg3_hist = collections.Counter()
    simp_c_hist = collections.Counter()
    d_plus_1_ok = 0
    adj_pair_ok = 0
    q_fixed_sign = 0
    q_all_even = 0
    q_palindromic = 0
    q_counter = collections.Counter()
    interesting_slices = []
    interesting_q = []

    total = len(uniq)
    for idx, h in enumerate(uniq.values(), 1):
        if idx % 100 == 0 or idx == total:
            print(f"[progress] {idx}/{total}", flush=True)
        t1 = TanglePD(*h["t1"][1:])
        t2 = TanglePD(*h["t2"][1:])
        A = numerator_glue(t1, t2)
        B = numerator_glue(t1.mutate(h["kind"]), t2)
        A.simplify("global")
        B.simplify("global")
        a, _ = P.hfk_laurent(A)
        b, _ = P.hfk_laurent(B)
        diff = {
            k: a.get(k, 0) - b.get(k, 0)
            for k in set(a) | set(b)
            if a.get(k, 0) != b.get(k, 0)
        }
        gA = max(al for (al, _d) in a)
        gB = max(al for (al, _d) in b)
        dg3 = abs(gA - gB)
        dg3_hist[dg3] += 1
        simp_c_hist[min(len(A.crossings), len(B.crossings))] += 1

        if check_d_plus_1(diff):
            d_plus_1_ok += 1

        # Group by delta
        by_d = collections.defaultdict(collections.Counter)
        by_a = collections.Counter()
        for (al, d), v in diff.items():
            by_d[d][al] += v
            by_a[al] += v

        active_ds = sorted(d for d, cnt in by_d.items() if any(cnt.values()))
        n_slices_hist[len(active_ds)] += 1

        slice_mults_this = []
        for d in active_ds:
            cv = poly_vec(by_d[d])
            km, _ = div_exact_vec(cv, -1)
            slice_mult_hist[km] += 1
            slice_mults_this.append((d, km, cv))

        if len(active_ds) == 2 and abs(active_ds[1] - active_ds[0] - 1) < 1e-9:
            v0 = poly_vec(by_d[active_ds[0]])
            v1 = poly_vec(by_d[active_ds[1]])
            if v0 == v1:
                adj_pair_ok += 1

        if any(km < 4 for (_d, km, _cv) in slice_mults_this) or len(active_ds) > 2:
            if len(interesting_slices) < 10:
                interesting_slices.append({
                    "group": h["group"],
                    "kind": h["kind"],
                    "t1": h["t1"][0],
                    "t2": h["t2"][0],
                    "n_slices": len(active_ds),
                    "slice_mults": [(d, km) for (d, km, _cv) in slice_mults_this],
                    "simp_c": [len(A.crossings), len(B.crossings)],
                    "dg3": dg3,
                })

        dv = poly_vec(by_a)
        km1, c1 = div_exact_vec(dv, -1)
        sum_mult_hist[km1] += 1
        # Factor out (t+1)^4 and (t-1)^2
        assert km1 >= 4
        # Divide dv by exact (t+1)^4 and (t-1)^2 using verified div_exact_vec
        def divide_once(vec, r):
            nxt = []
            acc = 0
            for v in vec[:-1]:
                acc = acc * r + v
                nxt.append(acc)
            assert acc * r + vec[-1] == 0, f"Exact div by (t-{r}) failed: {acc*r + vec[-1]}"
            return nxt

        q = list(dv)
        for _ in range(4):
            q = divide_once(q, -1)
        for _ in range(2):
            q = divide_once(q, 1)
        q_exact = q

        # Normalize sign so leading coeff > 0 for counting
        if q_exact[0] < 0:
            q_norm = [-v for v in q_exact]
        else:
            q_norm = list(q_exact)

        is_fixed = all(v >= 0 for v in q_norm)
        is_even = all(v % 2 == 0 for v in q_norm)
        is_pal = (q_norm == q_norm[::-1])
        if is_fixed:
            q_fixed_sign += 1
        if is_even:
            q_all_even += 1
        if is_pal:
            q_palindromic += 1
        if not is_fixed and len(interesting_q) < 10:
            interesting_q.append({
                "group": h["group"],
                "kind": h["kind"],
                "t1": h["t1"][0],
                "t2": h["t2"][0],
                "Q": q_norm,
                "mult": km1,
                "n_slices": len(active_ds),
                "simp_c": [len(A.crossings), len(B.crossings)],
            })
        q_counter[tuple(q_norm)] += 1

    out = {
        "total_unique": total,
        "d_plus_1_divides_count": d_plus_1_ok,
        "two_identical_adjacent_slices_count": adj_pair_ok,
        "n_slices_hist": dict(sorted(n_slices_hist.items())),
        "per_delta_slice_mult_t_plus_1": dict(sorted(slice_mult_hist.items())),
        "summed_D_mult_t_plus_1": dict(sorted(sum_mult_hist.items())),
        "abs_dg3_hist": dict(sorted(dg3_hist.items())),
        "min_simp_crossings_hist": dict(sorted(simp_c_hist.items())),
        "Q_all_even": q_all_even,
        "Q_palindromic": q_palindromic,
        "Q_fixed_sign": q_fixed_sign,
        "Q_distinct_count": len(q_counter),
        "Q_top_15": [{"Q": list(k), "count": v} for k, v in q_counter.most_common(15)],
        "interesting_slices_sample": interesting_slices,
        "non_fixed_sign_Q_sample": interesting_q,
    }
    out_path = os.path.join(HERE, "deep_760_structure.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)

    print(f"\n=== Deep 2-variable structure across {total} unique pairs ===")
    print(f"  (d+1) | Delta P(t,d): {d_plus_1_ok}/{total}")
    print(f"  2 identical adjacent delta-slices: {adj_pair_ok}/{total}")
    print(f"  #active delta-slices hist: {dict(sorted(n_slices_hist.items()))}")
    print(f"  per-delta-slice mult(t+1): {dict(sorted(slice_mult_hist.items()))}")
    print(f"  summed D(t) mult(t+1): {dict(sorted(sum_mult_hist.items()))}")
    print(f"  |dg3| hist: {dict(sorted(dg3_hist.items()))}")
    print(f"  Q(t): even={q_all_even}/{total}, pal={q_palindromic}/{total}, fixed_sign={q_fixed_sign}/{total}, distinct={len(q_counter)}")
    print(f"  min(simp_crossings) <= 14: {sum(v for k, v in simp_c_hist.items() if k <= 14)}/{total}")
    print(f"  non-fixed-sign Q examples: {len(interesting_q)}")
    print(f"  >2 slices or slice_mult<4 sample: {len(interesting_slices)}")
    if interesting_slices:
        for s in interesting_slices[:5]:
            print("   ", s)
    if interesting_q:
        for s in interesting_q[:5]:
            print("   non-fixed Q:", s)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
