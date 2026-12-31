"""Map T_a | P(p, -q) across a grid (p in {2,3,4,5}, q in {2,3,4,5,6,7})
to see how Q_delta(t) depends on (p, q) and mutation kind (R_x, R_y, R_z).
"""
from __future__ import annotations

import collections
import sys
import time
from pathlib import Path

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "v9_deep_structure" / "lemma_d_hunt"))
sys.path.insert(0, str(ROOT / "v9_deep_structure" / "case3b_round2"))
sys.path.insert(0, str(ROOT / "v9_deep_structure" / "zibrowius_tests"))

import test_possibility_b as P
from hunt_lemma_d import numerator_glue, pretzel_tangle
from test_t_ckmc import div_once, mult_at, parse_kht_morse, poly_vec

TA_WORD = "r1.l3.y0.y2.y0.y2.y2.u1.l3.y2.x4.y2.x4.x4.u3.x1.u2"


def poly_div_q(vec: list[int]) -> tuple[list[int] | None, bool | None]:
    if not vec:
        return None, None
    if mult_at(vec, -1) < 4 or mult_at(vec, 1) < 2:
        return None, False
    q = list(vec)
    for _ in range(4):
        q = div_once(q, -1)
    for _ in range(2):
        q = div_once(q, 1)
    if q[0] < 0:
        q = [-x for x in q]
    return q, all(x >= 0 for x in q)


def main() -> None:
    ta = parse_kht_morse(TA_WORD, n_top=2)
    t0 = time.time()
    print(f"T_a matching: {ta.matching()}, crossings: {len(ta.pd)}\n", flush=True)

    anomalies = 0
    hits = 0
    for p in (2, 3, 4, 5):
        for q in (2, 3, 4, 5, 6, 7):
            pr = pretzel_tangle(p, -q)
            for kind in ("R_x", "R_y"):
                A = numerator_glue(ta, pr)
                B = numerator_glue(ta, pr.mutate(kind))
                if len(A.link_components) != 1 or len(B.link_components) != 1:
                    continue
                A.backtrack(15)
                B.backtrack(15)
                A.simplify("global")
                B.simplify("global")
                if max(len(A.crossings), len(B.crossings)) > 26:
                    print(f"SKIP P({p},-{q}) {kind} c={[len(A.crossings), len(B.crossings)]}", flush=True)
                    continue
                a, _ = P.hfk_laurent(A)
                b, _ = P.hfk_laurent(B)
                per = collections.defaultdict(collections.Counter)
                for k in set(a) | set(b):
                    v = a.get(k, 0) - b.get(k, 0)
                    if v:
                        per[k[1]][k[0]] += v
                if not per:
                    continue
                hits += 1
                sm = {}
                sq = {}
                sfx = {}
                for d, cnt in sorted(per.items()):
                    cv = poly_vec(cnt)
                    sm[d] = mult_at(cv, -1)
                    qv, fx = poly_div_q(cv)
                    sq[d] = qv
                    sfx[d] = fx
                    if sm[d] < 4 or fx is False:
                        anomalies += 1
                # Print compactly if all slices have identical Q
                uniq = {tuple(v) if v else None for v in sq.values()}
                tag = " *** ANOMALY ***" if (any(v < 4 for v in sm.values()) or any(v is False for v in sfx.values())) else ""
                if len(uniq) == 1:
                    q_str = f"ALL_SAME={list(next(iter(uniq)))}"
                else:
                    q_str = f"{sq}"
                print(
                    f"P({p},-{q}) {pr.matching()[0]} {kind} c={len(A.crossings)} "
                    f"slices={sm} {q_str}{tag}",
                    flush=True,
                )
    print(f"\nDONE in {time.time()-t0:.1f}s | hits={hits} anomalies={anomalies}", flush=True)


if __name__ == "__main__":
    main()
