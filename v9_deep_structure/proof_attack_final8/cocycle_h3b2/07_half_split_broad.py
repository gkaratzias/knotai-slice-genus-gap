"""Broader verification of the half-space graded dimensions at s = 1/0.

Runs the corrected check of `06_half_complex_split.py` on a larger grid:
p in {+-1, +-3, +-5, +-7}, q in {1,2,3,4}, gcd(|p|,q)=1, 30 probes, both pairs.

For every probe and pair it verifies the graded dimensions

    dim H_A(aw) = u_r(aw + 1),    dim H_B(aw) = u_r(aw - 1),
    dim H(aw)   = u_r(aw + 1) + u_r(aw - 1) = (u+u^{-1}) u_r,

where H_A is spanned by classes having a cycle representative supported on
{connectors 0,3} U {leg A (aw=-1)} and H_B on
{connectors 0,3} U {leg B (aw=+1)}.

It also records how often H_A + H_B = H: the direct sum H = H_A (+) H_B is
FALSE in general (overlap/codim (1,1) or (2,2) in some blocks); see the
corrected note in `06_half_complex_split.py`.  Finite check, not a proof.
"""
from __future__ import annotations

import importlib.util
import math
import sys
from collections import Counter
from pathlib import Path

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
AUDIT = ROOT / "v9_deep_structure" / "counterexamples_and_audit"
sys.path.insert(0, str(AUDIT))

spec = importlib.util.spec_from_file_location("m06", HERE / "06_half_complex_split.py")
m06 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m06)

from test_general_slopes_and_B import build_in_pq


def main() -> int:
    w = (1, -1, -1, 1)
    probes = []
    for p in (-7, -5, -3, -1, 1, 3, 5, 7):
        for q in (1, 2, 3, 4):
            if math.gcd(abs(p), q) == 1:
                probes.append((p, q))
    R0 = m06.build_r_pq_safe(1, 0)
    _, MP = build_in_pq(1, 0, 1, 0)
    _, MQ = build_in_pq(1, 0, 1, 1)

    checks = 0
    failures = []
    stats = Counter()
    abH = 0
    for pair_name, M in [("P", MP), ("Q", MQ)]:
        for pq in probes:
            r = m06.build_r_pq_safe(*pq)
            ur = m06.aw_counts(r, R0, w)
            ui = m06.aw_counts(r, M, w)
            hs = m06.half_spans(r, M, w)
            for aw in sorted(set(ur) | set(ui) | set(hs)):
                H, A, B, AB, d2s = hs.get(aw, (0, 0, 0, 0, []))
                expA = ur.get(aw + 1, 0)
                expB = ur.get(aw - 1, 0)
                checks += 1
                good = (H == ui.get(aw, 0) == expA + expB and A == expA and B == expB)
                if not good:
                    failures.append((pair_name, pq, aw, H, ui.get(aw, 0), A, expA, B, expB, AB))
                if AB == H:
                    abH += 1
                stats[(A + B - AB, H - AB)] += 1
        print(f"pair {pair_name}: done")

    print(f"\nprobes: {len(probes)}")
    print(f"aw-block checks: {checks}, graded-dimension failures: {len(failures)}")
    for f in failures[:10]:
        print("  FAIL", f)
    print(f"A+B == H in {abH}/{checks} blocks; (overlap,codim) distribution: {dict(stats)}")
    if not failures:
        print("ALL BROAD GRADED-DIMENSION CHECKS PASS (EXIT = 0)")
        print("(Direct-sum H = H_A (+) H_B is NOT claimed; see 06 note.)")
        return 0
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
