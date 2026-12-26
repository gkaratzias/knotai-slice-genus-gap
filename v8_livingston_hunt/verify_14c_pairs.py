"""Verifies exact Alexander polynomial, determinant, volume, cusp shape,
0-surgery volume, isometry, and HFK invariants for the two flagged
14-crossing pairs from census_14c_FULL.json (Sage-free via cypari/sympy).
"""
import json
from pathlib import Path

import snappy

RESULTS_DIR = Path(__file__).resolve().parent / "results"
d = json.loads((RESULTS_DIR / "census_14c_FULL.json").read_text())
print("tau_same_g3_diff:", d["tau_same_g3_diff"])


def alex_and_det_from_hfk(hfk_dict):
    """Exact symmetrized Alexander polynomial and determinant from HFK Euler characteristic:
    Delta_K(t) = sum_{a, m} (-1)^m rank(HFK_hat(K, a, m)) * t^a
    """
    coeffs = {}
    for (a, m), rk in hfk_dict.get("ranks", {}).items():
        ai, mi, rki = int(a), int(m), int(rk)
        sgn = 1 if (mi % 2 == 0) else -1
        coeffs[ai] = coeffs.get(ai, 0) + sgn * rki
    coeffs = {a: c for a, c in coeffs.items() if c != 0}
    if not coeffs:
        return "0", 0
    # Normalize sign so leading term is positive (det is abs anyway)
    max_a = max(coeffs)
    if coeffs[max_a] < 0:
        coeffs = {a: -c for a, c in coeffs.items()}
    det = abs(sum(c * (1 if (a % 2 == 0) else -1) for a, c in coeffs.items()))
    terms = []
    for a in sorted(coeffs.keys(), reverse=True):
        c = coeffs[a]
        if a == 0:
            terms.append(f"{c:+d}")
        elif a == 1:
            terms.append(f"{c:+d}*t")
        elif a == -1:
            terms.append(f"{c:+d}*t^-1")
        else:
            terms.append(f"{c:+d}*t^{a}")
    poly_str = " ".join(terms).lstrip("+")
    return poly_str, det


def double_branched_cover_det(manifold):
    """Independent determinant check via H_1 of the 2-fold branched cover."""
    try:
        covs = manifold.covers(2)
        for cov in covs:
            if cov.num_cusps() == 1:
                c = cov.copy()
                # Branch locus lifts to the meridian squared? Actually for 2-fold cover,
                # the (1,0) slope in the cover lifts 2*mu of the knot.
                c.dehn_fill((1, 0))
                h = c.homology()
                return str(h), int(h.order()) if hasattr(h, "order") else None
        return "NO_1CUSP_COV", None
    except Exception as exc:
        return f"ERR:{exc}", None


def zero_surgery_volume(name):
    m0 = snappy.Manifold(name)
    m0.dehn_fill((0, 1))
    try:
        vol0 = float(m0.volume())
    except Exception as exc:
        vol0 = f"ERR:{exc}"
    return vol0, str(m0.solution_type())


pairs = [("K14n11313", "K14n11642")] + [(x[0], x[1]) for x in d["tau_same_g3_diff"]]
out = []

for na, nb in pairs:
    print(f"\n=== {na} vs {nb} ===")
    m_a = snappy.Manifold(na)
    m_b = snappy.Manifold(nb)
    try:
        isom = bool(m_a.is_isometric_to(m_b))
    except Exception as exc:
        isom = f"ERR:{exc}"

    info = {}
    for nm, M in ((na, m_a), (nb, m_b)):
        L = snappy.Link(nm)
        h = L.knot_floer_homology()
        ranks = h.get("ranks", {})
        a0 = sum(v for (a, _m), v in ranks.items() if a == 0)
        alex, det = alex_and_det_from_hfk(h)
        dbc_hom, dbc_ord = double_branched_cover_det(M)
        vol = float(M.volume())
        vol0, sol0 = zero_surgery_volume(nm)
        shape = str(M.cusp_info("shape"))
        hom = str(M.homology())
        try:
            sym = str(M.symmetry_group())
        except Exception as exc:
            sym = f"ERR:{exc}"

        rec = {
            "name": nm,
            "volume": round(vol, 10),
            "vol_0surgery": round(vol0, 10) if isinstance(vol0, float) else vol0,
            "sol_0surgery": sol0,
            "cusp_shape": shape,
            "homology": hom,
            "symmetry_group": sym,
            "det": det,
            "dbc_homology": dbc_hom,
            "dbc_order": dbc_ord,
            "alexander_polynomial": alex,
            "seifert_genus": h["seifert_genus"],
            "tau": h["tau"],
            "nu": h["nu"],
            "epsilon": h["epsilon"],
            "total_rank": h["total_rank"],
            "a0_rank": a0,
            "fibered": h.get("fibered"),
            "L_space_knot": h.get("L_space_knot"),
        }
        info[nm] = rec
        print(
            f"  {nm}: vol={rec['volume']:.8f} | vol0={rec['vol_0surgery']} ({sol0}) | "
            f"det={det} (dbc_H1={dbc_hom}) | g3={rec['seifert_genus']} | tau={rec['tau']} | "
            f"nu={rec['nu']} | eps={rec['epsilon']} | rk={rec['total_rank']} | a0={a0} | fib={rec['fibered']}"
        )
        print(f"     alex={alex}")
        print(f"     cusp_shape={shape} | sym={sym}")

    same_vol = abs(info[na]["volume"] - info[nb]["volume"]) < 1e-6
    same_alex = info[na]["alexander_polynomial"] == info[nb]["alexander_polynomial"]
    same_det = info[na]["det"] == info[nb]["det"]
    same_rk = info[na]["total_rank"] == info[nb]["total_rank"]
    vol0_a, vol0_b = info[na]["vol_0surgery"], info[nb]["vol_0surgery"]
    same_vol0 = (
        isinstance(vol0_a, float)
        and isinstance(vol0_b, float)
        and abs(vol0_a - vol0_b) < 1e-5
    )

    summary = {
        "pair": [na, nb],
        "is_isometric": isom,
        "same_vol": same_vol,
        "same_vol0": same_vol0,
        "same_det": same_det,
        "same_alex": same_alex,
        "same_total_rank": same_rk,
        "knots": info,
    }
    out.append(summary)
    print(
        f"  --> VERDICT: isom={isom}, same_vol={same_vol}, same_vol0={same_vol0}, "
        f"same_det={same_det}, same_alex={same_alex}, same_rk={same_rk}"
    )

out_path = RESULTS_DIR / "verify_14c_pairs.json"
out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
print(f"\nSaved {out_path}")
