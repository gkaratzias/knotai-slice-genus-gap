"""Same-slope pairings at s = 1/0: which algebraic object is i_1(1/0;P)?

The geometric picture: i_1(1/0;P) is a 2-fold cover of the rational curve
r(1/0) (the two long legs x = +-eps project to the same rational circle in
S^2, since they are exchanged by iota), with the two connectors as switch arcs.
The two sheets carry aw = -1 and aw = +1.

A naive algebraic guess would be that the type D module M_P of i_1(1/0;P) is
isomorphic to R0 (x) V_t, where R0 is the module of r(1/0) and V_t = u + u^-1.
This script checks the same-slope pairings that distinguish the two:

  A  HF(R0, R0)   = {(0,0):1, (2,0):1}                  (R0 self-pairing)
  B  HF(R0, M_P)  = 0,  HF(R0, M_Q) = 0                  (disjoint at slope 1/0)
  C  HF(M_P, M_P) = (1+d) * V_t^2,  same for M_Q
  D  HF(M_P, M_Q) = 0

(C) matches V_t^2 * HF(R0,R0), so M_P behaves like R0 (x) V_t in its
self-pairing and against rational curves; but (D) HF(M_P,M_Q) = 0, whereas
HF(R0 (x) V_t, R0 (x) V_t) = V_t^2 HF(R0,R0) != 0.  Hence M_P is NOT
isomorphic to R0 (x) V_t as an algebraic object: P and Q are two distinct
"lifts" with the same rational shadow, orthogonal to each other.  This is why
the geometric (cover) argument, not a module direct sum, is the right route
for lemma (L).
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
sys.path.insert(0, str(AUDIT))

from test_general_slopes_and_B import build_in_pq
from test_zibrowius_pairing import build_type_d_from_segments
from verify_lemma_B_and_det2 import check_curved_undirected
from verify_all_mor import compute_mor_exact_stable


def build_r_pq_safe(p: int, q: int):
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


def pair(mod1, mod2, w, ml=12):
    d1, a1 = check_curved_undirected("m1", *mod1, w)
    d2, a2 = check_curved_undirected("m2", *mod2, w)
    st, _, _ = compute_mor_exact_stable(*mod1, d1, a1, *mod2, d2, a2, max_len=ml, alex_weights=w)
    return Counter(st)


def main() -> int:
    w = (1, -1, -1, 1)
    R0 = build_r_pq_safe(1, 0)
    _, MP = build_in_pq(1, 0, 1, 0)
    _, MQ = build_in_pq(1, 0, 1, 1)

    results = {}
    for name, m1, m2 in [
        ("HF(R0,R0)", R0, R0),
        ("HF(R0,MP)", R0, MP),
        ("HF(R0,MQ)", R0, MQ),
        ("HF(MP,MP)", MP, MP),
        ("HF(MQ,MQ)", MQ, MQ),
        ("HF(MP,MQ)", MP, MQ),
    ]:
        r = pair(m1, m2, w)
        results[name] = r
        print(f"{name:12s} = {dict(sorted(r.items()))}")

    # checks
    assert dict(results["HF(R0,R0)"]) == {(0, 0): 1, (2, 0): 1}, results["HF(R0,R0)"]
    assert sum(results["HF(R0,MP)"].values()) == 0
    assert sum(results["HF(R0,MQ)"].values()) == 0
    exp_self = Counter({(0, 0): 2, (0, 2): 1, (0, -2): 1, (2, 0): 2, (2, 2): 1, (2, -2): 1})
    assert results["HF(MP,MP)"] == exp_self, results["HF(MP,MP)"]
    assert results["HF(MQ,MQ)"] == exp_self, results["HF(MQ,MQ)"]
    assert sum(results["HF(MP,MQ)"].values()) == 0

    print("\nA-C and D hold: M_P and M_Q have the same rational shadow (R0 x V_t)")
    print("but HF(M_P,M_Q)=0, so M_P is not isomorphic to R0 x V_t.")
    print("SAME-SLOPE STRUCTURE VERIFIED (EXIT = 0)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
