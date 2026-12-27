"""Inspect signed per-delta-slice quotients Q_d(t) = D_d(t) / ((t-1)^2 (t+1)^4)
for the 3-slice pairs found in analyze_760_deep.py."""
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


def div_once(v, r):
    nxt, acc = [], 0
    for x in v[:-1]:
        acc = acc * r + x
        nxt.append(acc)
    assert acc * r + v[-1] == 0
    return nxt


def q_signed(by_a):
    lo, hi = min(by_a), max(by_a)
    c = [by_a.get(a, 0) for a in range(lo, hi + 1)]
    while c and c[0] == 0:
        c.pop(0)
    while c and c[-1] == 0:
        c.pop()
    for _ in range(4):
        c = div_once(c, -1)
    for _ in range(2):
        c = div_once(c, 1)
    return c, min(k for k, v in by_a.items() if v != 0), max(k for k, v in by_a.items() if v != 0)


def main():
    with open(os.path.join(HERE, "mutant_hits.jsonl"), "r", encoding="utf-8") as f:
        hits = [json.loads(line) for line in f if line.strip()]
    targets = {
        "(P(2,-5)*P(2,-5))*v1",
        "(P(4,-3)*P(2,-5))*v1",
        "(P(2,-3)*P(2,-5))*v-1",
        "(P(4,-3)*P(2,-3))*v1",
    }
    seen = set()
    shown = 0
    for h in hits:
        if h["t2"][0] not in targets or h["kind"] != "R_x":
            continue
        key = json.dumps([h["t1"][1:], h["t2"][1:]])
        if key in seen:
            continue
        seen.add(key)
        t1, t2 = TanglePD(*h["t1"][1:]), TanglePD(*h["t2"][1:])
        A, B = numerator_glue(t1, t2), numerator_glue(t1.mutate("R_x"), t2)
        A.simplify("global")
        B.simplify("global")
        a, _ = P.hfk_laurent(A)
        b, _ = P.hfk_laurent(B)
        by_d = collections.defaultdict(collections.Counter)
        for k in set(a) | set(b):
            v = a.get(k, 0) - b.get(k, 0)
            if v:
                by_d[k[1]][k[0]] += v
        ds = sorted(d for d, c in by_d.items() if any(c.values()))
        if len(ds) != 3:
            continue
        t1_name, t2_name = h["t1"][0], h["t2"][0]
        print(f"=== {t1_name} | {t2_name} | ds={ds} ===")
        for d in ds:
            q, lo, hi = q_signed(by_d[d])
            print(f"  d={d:+d} (A in [{lo},{hi}]): Q_d = {q}")
        shown += 1
        if shown >= 6:
            break


if __name__ == "__main__":
    main()
