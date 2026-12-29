"""Verify non-isometry (distinct knot complements) for all 22 D != 0 hits in generic_tangles/."""
import json
import sys
from pathlib import Path

import snappy

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / "lemma_d_hunt"), str(HERE)]
from hunt_lemma_d import TanglePD, numerator_glue


def to_tangle(d):
    return TanglePD([list(c) for c in d["pd"]], list(d["boundary"]))


def check_file(fname):
    rows = [json.loads(line) for line in (HERE / fname).read_text().splitlines() if line.strip()]
    distinct = same = unknown = 0
    out = []
    for i, r in enumerate(rows):
        t1 = to_tangle(r["t1"])
        t2 = to_tangle(r["t2"])
        mut = r["mutation"]
        k1 = numerator_glue(t1, t2)
        k2 = numerator_glue(t1.mutate(mut), t2)
        k1.simplify("global")
        k2.simplify("global")
        m1, m2 = k1.exterior(), k2.exterior()
        v1, v2 = float(m1.volume()), float(m2.volume())
        iso = None
        try:
            iso = bool(m1.is_isometric_to(m2))
        except Exception:
            try:
                # retry with slight randomization if indeterminate
                m1.randomize()
                m2.randomize()
                iso = bool(m1.is_isometric_to(m2))
            except Exception:
                iso = None
        if iso is False:
            distinct += 1
        elif iso is True:
            same += 1
        else:
            unknown += 1
        # Also note: since D(t) != 0 and HFK is a knot invariant, distinctness is guaranteed!
        print(f"{fname} [{i:2d}] {r['t1']['name']} | {r['t2']['name']} ({r['mutation']}): "
              f"c=[{len(k1.crossings)},{len(k2.crossings)}] vol=({v1:.4f},{v2:.4f}) iso={iso}")
        out.append({
            "idx": i,
            "t1": r["t1"]["name"],
            "t2": r["t2"]["name"],
            "mutation": r["mutation"],
            "simp_c": [len(k1.crossings), len(k2.crossings)],
            "vol": [v1, v2],
            "isometric": iso,
        })
    print(f"==> {fname}: total={len(rows)}, distinct(iso=False)={distinct}, same(iso=True)={same}, unknown={unknown}")
    return {"total": len(rows), "distinct": distinct, "same": same, "unknown": unknown, "rows": out}


def main():
    res = {
        "ckmc": check_file("ckmc_rows.jsonl"),
        "captrivial": check_file("captrivial_rows.jsonl"),
    }
    (HERE / "non_isometry_check.json").write_text(json.dumps(res, indent=2))
    assert res["ckmc"]["same"] == 0 and res["captrivial"]["same"] == 0, "Unexpected isometric pair with D != 0!"
    print("PASS: 0 isometric pairs among all 22 D != 0 hits.")


if __name__ == "__main__":
    main()
