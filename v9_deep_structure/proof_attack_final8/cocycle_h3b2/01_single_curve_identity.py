"""Single-curve sharpening of the H3b-2 (arbitrary-n) identity.

Context
-------
Theorem H3b-2 Part (2) of `proof_attack_final6/h3b_halfwidth_proof/REPORT.md`:
for s = p_s/q_s with v_s != v_w and p/q != s with v_{p/q} != v_w,

    HF(r(p/q), i_n(s; P) (+) i_n(s; Q))
        = 2n (u + u^-1) HF(r(p/q), r(s)).

The proof sketch there says P contributes u^{+1} and Q contributes u^{-1}.
The exact computation shows a **stronger and more symmetric** statement:

    HF(r(p/q), i_n(s; P)) = n (u + u^-1) HF(r(p/q), r(s))     (same for Q !).

So each single irrational curve contributes *both* shifts, and the P/Q split
is not needed at all; the pair identity is then immediate.  This script
verifies the single-curve identity (and u_P == u_Q) over the same w_H setup as
Test 4 of `09_verify_all_h3b_proof.py`: s in 7 slopes, p/q in 9 probes,
n = 1,2,3,4.

Two-step proof strategy suggested by the data
---------------------------------------------
(B) n-fold traversal: i_n(s; P) is the same immersed curve image as i_1(s; P)
    traversed n times (top loop repeated n times, bottom loop repeated n times,
    turning points equivalent mod (2Z)^2).  For v_s != v_w there are no bigons,
    so the Mor differential vanishes and the graded chain group is the graded
    set of intersections; every intersection of r(p/q) with i_1(s; P) repeats
    n times with the same local Alexander grading.  Hence HF(r, i_n) = n HF(r, i_1).
(A) Base n = 1: HF(r(p/q), i_1(s; P)) = (u + u^-1) HF(r(p/q), r(s)) for both
    P and Q.  The +eps and -eps parallel loops of the puncture line contribute
    the two shifts u^{+1}, u^{-1} of the centered rational pairing.
(A) is the remaining line-by-line cocycle/grading check for general s; (B) is
the multiplicity bookkeeping.  This script establishes the target identity
computationally; it does not prove (A).
"""
from __future__ import annotations

import math
import sys
from collections import Counter
from pathlib import Path

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
AUDIT = ROOT / "v9_deep_structure" / "counterexamples_and_audit"
H3B = ROOT / "v9_deep_structure" / "proof_attack_final6" / "h3b_halfwidth_proof"
sys.path.insert(0, str(AUDIT))

from test_general_slopes_and_B import build_in_pq
from test_zibrowius_pairing import build_type_d_from_segments
from verify_all_mor import compute_mor_exact_stable
from verify_lemma_B_and_det2 import check_curved_undirected


def build_r_pq_safe(p: int, q: int):
    """Rational curve r(p/q) (same construction as in h3b/09)."""
    assert math.gcd(abs(p), abs(q)) == 1
    if q < 0 or (q == 0 and p < 0):
        p, q = -p, -q
    if q > 0:
        x0 = 0.01 / (abs(p) + abs(q) + 10)
        y0 = (p * x0 - 0.5) / q
    else:
        y0 = 0.01 / (abs(p) + 10)
        x0 = (0.5 + q * y0) / p
    events = []
    if q > 0:
        for k in range(math.floor(x0) + 1, math.floor(x0 + 2 * q) + 1):
            t = (k - x0) / q
            if 0 < t < 2:
                events.append((t, "x", k))
    if p != 0:
        lo = math.floor(min(y0, y0 + 2 * p)) + 1
        hi = math.floor(max(y0, y0 + 2 * p))
        for k in range(lo, hi + 1):
            t = (k - y0) / p
            if 0 < t < 2:
                events.append((t, "y", k))
    events.sort()
    edge_id = lambda ax, k: (0 if k % 2 == 0 else 2) if ax == "x" else (1 if k % 2 == 0 else 3)
    m = len(events)
    segs = []
    for idx in range(m):
        t1, ax1, k1 = events[idx]
        t2, ax2, k2 = events[(idx + 1) % m]
        tm = (t1 + t2 + (2.0 if idx == m - 1 else 0.0)) / 2.0
        ix, iy = math.floor(x0 + tm * q), math.floor(y0 + tm * p)
        u_id, v_id = edge_id(ax1, k1), edge_id(ax2, k2)
        typ, L = ("p", (v_id - u_id) % 4) if (ix + iy) % 2 == 0 else ("q", (u_id - v_id) % 4)
        segs.append((idx, u_id, typ, L, (idx + 1) % m, v_id))
    return build_type_d_from_segments(segs)


def exact_u_dict(mod1, mod2, w=(1, -1, -1, 1), max_len=12):
    """Exact centered graded HF polynomial (same normalization as h3b/09)."""
    d1, a1 = check_curved_undirected("m1", *mod1, w)
    d2, a2 = check_curved_undirected("m2", *mod2, w)
    m1 = (min(a1.values()) + max(a1.values())) / 2
    m2 = (min(a2.values()) + max(a2.values())) / 2
    st, _, _ = compute_mor_exact_stable(*mod1, d1, a1, *mod2, d2, a2, max_len=max_len, alex_weights=w)
    out = Counter()
    shift = m1 - m2
    for (_dd2, awv), mult in st.items():
        out[awv + shift] += int(mult)
    return out


def main() -> int:
    w = (1, -1, -1, 1)  # w_H
    slopes = [(1, 0), (1, 1), (1, 2), (-1, 2), (3, 2), (1, 3), (3, 1)]
    probes = [(1, 0), (1, 1), (-1, 1), (1, 2), (3, 2), (1, 3), (3, 4), (-1, 3), (5, 2)]
    ns = (1, 2, 3, 4)

    total = 0
    okP = okQ = okpair = ok_same = 0
    bad = []
    for s in slopes:
        rs = build_r_pq_safe(*s)
        for n in ns:
            _, cP = build_in_pq(s[0], s[1], n, 0)
            _, cQ = build_in_pq(s[0], s[1], n, 1)
            for pq in probes:
                if pq == s:
                    continue
                rpq = build_r_pq_safe(*pq)
                uP = exact_u_dict(rpq, cP, w)
                uQ = exact_u_dict(rpq, cQ, w)
                ur = exact_u_dict(rpq, rs, w)
                pred = Counter()
                for a, m in ur.items():
                    pred[a + 1] += n * m
                    pred[a - 1] += n * m
                pair = Counter(uP)
                for a, m in uQ.items():
                    pair[a] += m
                pair_pred = Counter()
                for a, m in ur.items():
                    pair_pred[a + 1] += 2 * n * m
                    pair_pred[a - 1] += 2 * n * m
                total += 1
                if dict(uP) == dict(pred):
                    okP += 1
                else:
                    bad.append(("P", s, n, pq, dict(uP), dict(pred)))
                if dict(uQ) == dict(pred):
                    okQ += 1
                else:
                    bad.append(("Q", s, n, pq, dict(uQ), dict(pred)))
                if dict(uP) == dict(uQ):
                    ok_same += 1
                if dict(pair) == dict(pair_pred):
                    okpair += 1
        print(f"  done s={s[0]}/{s[1]}")

    print()
    print(f"total (s, n, pq) cases: {total}")
    print(f"u_P == n (u + u^-1) u_r : {okP}/{total}")
    print(f"u_Q == n (u + u^-1) u_r : {okQ}/{total}")
    print(f"u_P == u_Q              : {ok_same}/{total}")
    print(f"u_P + u_Q == 2n(u+u^-1)u_r : {okpair}/{total}")
    if bad:
        print("FAILURES (first 5):")
        for b in bad[:5]:
            print(" ", b[0], "s=", b[1], "n=", b[2], "pq=", b[3], "got=", b[4], "pred=", b[5])
        return 1
    print("\nALL SINGLE-CURVE AND PAIR IDENTITIES PASS (EXIT = 0)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
