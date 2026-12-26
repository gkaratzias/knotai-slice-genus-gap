"""Recomputes 2-fold branched cover volume & solution_type properly (with
filled_triangulation + randomize retries) and checks pairwise isometry of
Sigma_2(K_a) vs Sigma_2(K_b) for all 16 remaining 14c pairs.
"""
from __future__ import annotations

import json
from pathlib import Path

import snappy

ROOT = Path(__file__).resolve().parents[1]
PREV = ROOT / "v9_deep_structure" / "results" / "resolved_final_41.json"
OUT = ROOT / "v9_deep_structure" / "results" / "last_16_dbc_verified.json"


def get_dbc_manifold(name: str):
    M = snappy.Manifold(name)
    for cov in M.covers(2):
        if cov.num_cusps() != 1:
            continue
        c = cov.copy()
        c.dehn_fill((1, 0))
        try:
            cf = snappy.Manifold(c.filled_triangulation())
        except Exception:
            cf = c
        best = cf
        best_sol = str(cf.solution_type())
        if best_sol == "all tetrahedra positively oriented":
            return best, best_sol
        for _ in range(12):
            try:
                trial = cf.copy()
                trial.randomize()
                sol = str(trial.solution_type())
                if sol == "all tetrahedra positively oriented":
                    return trial, sol
                if "positively" in sol or "negatively" in sol:
                    best, best_sol = trial, sol
            except Exception:
                continue
        return best, best_sol
    return None, "NO_1CUSP_COV"


def main() -> None:
    prev = json.loads(PREV.read_text(encoding="utf-8"))
    items = prev["still_unresolved"]
    out = []
    for item in items:
        na, nb = item["pair"]
        ca, sa = get_dbc_manifold(na)
        cb, sb = get_dbc_manifold(nb)
        va = round(float(ca.volume()), 6) if ca is not None else None
        vb = round(float(cb.volume()), 6) if cb is not None else None
        same_vol = (va is not None and vb is not None and abs(va - vb) < 1e-4)
        isom = None
        if ca is not None and cb is not None:
            try:
                isom = bool(ca.is_isometric_to(cb))
            except Exception as exc:
                isom = f"ERR:{exc}"
        rec = {
            "pair": [na, nb],
            "dbc_vol": [va, vb],
            "same_dbc_vol": same_vol,
            "dbc_isom": isom,
            "sol_a": sa,
            "sol_b": sb,
        }
        out.append(rec)
        print(
            f"  {na:10s} vs {nb:10s} | dbc_vol={str(va):>9s} vs {str(vb):>9s} "
            f"| same={str(same_vol):5s} | isom={str(isom):5s} | sol={sa[:12]}/{sb[:12]}"
        )

    n_same = sum(1 for r in out if r["same_dbc_vol"])
    n_isom = sum(1 for r in out if r["dbc_isom"] is True)
    print(f"\nSummary: same_dbc_vol={n_same}/{len(out)} | dbc_isom={n_isom}/{len(out)}")
    OUT.write_text(json.dumps({
        "n_pairs": len(out),
        "same_dbc_vol_count": n_same,
        "dbc_isom_count": n_isom,
        "records": out,
    }, indent=2), encoding="utf-8")
    print(f"Saved: {OUT}")


if __name__ == "__main__":
    main()
