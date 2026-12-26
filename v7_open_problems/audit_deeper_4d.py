"""Audits ALL deeper 4D / concordance / homology invariants in database_knotinfo 2026.12.16
and tests `knot_floer_homology` extra invariants (modulus, Upsilon/CFK-style data) on the
19 unsolved prime knots (<=13c).
"""
from __future__ import annotations

import re

import snappy
from database_knotinfo import link_list


def main():
    ks = [r for r in link_list() if r.get("name") not in (None, "", "Name", "name", "0_1")]
    all_keys = [k for k in ks[0].keys() if not k.endswith("_anon")]
    d4_keys = [
        k for k in all_keys
        if any(w in k.lower() for w in [
            "four", "4d", "slice", "ribbon", "concord", "upsilon", "tau",
            "rasmussen", "khovanov", "floer", "unknot", "positive", "qp",
            "heegaard", "s_inv", "arf", "fox", "milnor",
        ])
    ]
    print(f"Available 4D/concordance/homology keys ({len(d4_keys)}):")
    print(" ", d4_keys)
    print()

    unk = [r for r in ks if not re.fullmatch(r"\d+", str(r.get("smooth_four_genus", "")).strip())]
    show = [
        k for k in [
            "smooth_four_genus", "topological_four_genus", "smooth_concordance_genus",
            "smooth_4d_crosscap_number", "double_slice_genus", "unknotting_number",
            "arf_invariant", "strongly_quasipositive", "quasipositive", "positive",
            "khovanov_torsion", "rasmussen_invariant", "ozsvath_szabo_tau_invariant",
            "smooth_concordance_crosscap_number",
        ]
        if k in ks[0]
    ]
    print(f"=== Deeper 4D Invariants for ALL {len(unk)} Unsolved Knots ===")
    for r in unk:
        parts = []
        for k in show:
            v = str(r.get(k, "")).strip()
            if v not in ("", "Unknown", "unknown"):
                short_k = k.replace("smooth_", "sm_").replace("topological_", "top_").replace("concordance_", "conc_").replace("ozsvath_szabo_", "").replace("rasmussen_invariant", "s")
                parts.append(f"{short_k}={v}")
        print(f"  {r['name']:10s} | " + " | ".join(parts))

    # Also test knot_floer_homology modulus/finite-field check on the 6 [0,1] knots!
    print("\n=== knot_floer_homology() Finite-Field Check (prime=2,3,5) on 6 [0,1] Knots ===")
    import knot_floer_homology
    print("knot_floer_homology exports:", [x for x in dir(knot_floer_homology) if not x.startswith("_")])
    for r in unk:
        if str(r.get("smooth_four_genus", "")).strip() != "[0,1]":
            continue
        sn = r["name"].replace("_", "")
        L = snappy.Link(sn)
        res_p = {}
        for p in (2, 3, 5):
            try:
                h = L.knot_floer_homology(prime=p)
                res_p[p] = (h.get("tau"), h.get("nu"), h.get("epsilon"), h.get("total_rank"))
            except Exception as e:
                res_p[p] = f"err:{e}"
        print(f"  {r['name']:10s} | F2/F3/F5 (tau,nu,eps,rk) = {res_p}")


if __name__ == "__main__":
    main()
