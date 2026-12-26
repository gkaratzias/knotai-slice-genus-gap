"""Deep diagnostic check on the final 16 / 542 unresolved 14c pairs:
  1. Verify exact 0-surgery volume, 2-fold branched cover volume & H_1, and mirror isometry.
  2. Check 1-step (200 backtrack tries, both directions) on K14n22185 vs K14n22589 specifically.
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import snappy
from spherogram import Link

from resolve_103_missing_mutations import one_step_mutants

ROOT = Path(__file__).resolve().parents[1]
PREV = ROOT / "v9_deep_structure" / "results" / "resolved_final_41.json"
OUT = ROOT / "v9_deep_structure" / "results" / "last_16_diagnostics.json"


def dbl_branched_cover_info(name: str) -> tuple[float | None, str]:
    try:
        M = snappy.Manifold(name)
        for cov in M.covers(2):
            if cov.num_cusps() == 1:
                c = cov.copy()
                c.dehn_fill((1, 0))
                try:
                    vol = round(float(c.volume()), 6)
                except Exception:
                    vol = None
                return vol, str(c.homology())
        return None, "NO_1CUSP_COV"
    except Exception as exc:
        return None, f"ERR:{exc}"


def surgery_vols(name: str, slopes=((0, 1), (1, 1), (-1, 1), (2, 1), (-2, 1))) -> dict:
    out = {}
    for s in slopes:
        m = snappy.Manifold(name)
        m.dehn_fill(s)
        try:
            out[str(s)] = round(float(m.volume()), 6)
        except Exception:
            out[str(s)] = None
    return out


def main() -> None:
    t0 = time.time()
    prev = json.loads(PREV.read_text(encoding="utf-8"))
    items = prev["still_unresolved"]
    print(f"Diagnosing final {len(items)} unresolved 14c pairs...\n")

    records = []
    for item in items:
        na, nb = item["pair"]
        ma = snappy.Manifold(na)
        mb = snappy.Manifold(nb)
        va, vb = round(float(ma.volume()), 8), round(float(mb.volume()), 8)
        dva, h1a = dbl_branched_cover_info(na)
        dvb, h1b = dbl_branched_cover_info(nb)
        sva = surgery_vols(na)
        svb = surgery_vols(nb)
        same_dbc_vol = (dva is not None and dvb is not None and abs(dva - dvb) < 1e-4)
        same_surg0 = (sva["(0, 1)"] is not None and svb["(0, 1)"] is not None and abs(sva["(0, 1)"] - svb["(0, 1)"]) < 1e-4)
        same_surg1 = (sva["(1, 1)"] is not None and svb["(1, 1)"] is not None and abs(sva["(1, 1)"] - svb["(1, 1)"]) < 1e-4)
        same_surgm1 = (sva["(-1, 1)"] is not None and svb["(-1, 1)"] is not None and abs(sva["(-1, 1)"] - svb["(-1, 1)"]) < 1e-4)
        rec = {
            "pair": [na, nb],
            "vol": [va, vb],
            "dbc_vol": [dva, dvb],
            "dbc_H1": [h1a, h1b],
            "same_dbc_vol": same_dbc_vol,
            "same_surg0": same_surg0,
            "same_surg1": same_surg1,
            "same_surg_m1": same_surgm1,
            "surg_a": sva,
            "surg_b": svb,
        }
        records.append(rec)
        print(
            f"  {na:10s} vs {nb:10s} | vol={va:.6f} | dbc_vol={dva} vs {dvb} ({'SAME' if same_dbc_vol else 'DIFF!'}) "
            f"| H1={h1a}/{h1b} | s0={same_surg0} s+1={same_surg1} s-1={same_surgm1}"
        )

    # Extra deep backtrack (200 tries) specifically on K14n22185 vs K14n22589
    print("\nExtra deep backtrack (200 tries) on K14n22185 vs K14n22589...")
    special_hit = None
    for (na, nb) in (("K14n22185", "K14n22589"), ("K14n22589", "K14n22185")):
        target_M = snappy.Manifold(nb)
        for t_i in range(200):
            L = snappy.Link(na)
            try:
                L.backtrack(steps=4 + (t_i % 10) * 2)
                L.simplify("basic")
                L = Link(L.PD_code())
            except Exception:
                continue
            for Lm, mtype, pname, dirs in one_step_mutants(L, max_cycles=160):
                try:
                    if Lm.exterior().is_isometric_to(target_M):
                        special_hit = {"from": na, "to": nb, "try": t_i, "type": mtype, "perm": pname, "dirs": dirs}
                        break
                except Exception:
                    continue
            if special_hit:
                break
        if special_hit:
            break
    print("  K14n22185 vs K14n22589 hit:", special_hit)

    OUT.write_text(json.dumps({
        "elapsed_s": round(time.time() - t0, 1),
        "records": records,
        "k14n22185_200try_hit": special_hit,
    }, indent=2), encoding="utf-8")
    print(f"\nSaved: {OUT}")


if __name__ == "__main__":
    main()
