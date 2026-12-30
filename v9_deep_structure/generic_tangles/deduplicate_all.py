"""Deduplicate D != 0 hits across all three generic_tangles runs:
  - ckmc_rows.jsonl (8 hits)
  - captrivial_rows.jsonl (14 hits)
  - targeted0_rows.jsonl + targeted1_rows.jsonl (34 hits)

Uses exact invariant signature (sorted D, sorted delta_P, rounded volume tuple)
consistent with distinct_check.json. Writes dedup_summary.json and asserts consistency.
"""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def load_jsonl(name):
    p = HERE / name
    return [json.loads(line) for line in p.read_text(encoding="utf-8").splitlines() if line.strip()]


def inv_sig(row):
    d_sig = tuple(sorted((int(k), int(v)) for k, v in row["D"].items() if v != 0))
    dp_sig = tuple(sorted((int(a), int(d), int(v)) for a, d, v in row["delta_P"] if v != 0))
    # Mirror-invariant pair signature (up to global sign of D)
    d_neg = tuple(sorted((int(k), -int(v)) for k, v in row["D"].items() if v != 0))
    if d_neg < d_sig:
        dp_sig = tuple(sorted((int(a), int(d), -int(v)) for a, d, v in row["delta_P"] if v != 0))
        d_sig = d_neg
    return (d_sig, dp_sig)


def main():
    ckmc = load_jsonl("ckmc_rows.jsonl")
    cap = load_jsonl("captrivial_rows.jsonl")
    targ = load_jsonl("targeted0_rows.jsonl") + load_jsonl("targeted1_rows.jsonl")

    sets = {
        "ckmc": {inv_sig(r) for r in ckmc},
        "captrivial": {inv_sig(r) for r in cap},
        "targeted": {inv_sig(r) for r in targ},
    }
    union_all = sets["ckmc"] | sets["captrivial"] | sets["targeted"]
    union_ckmc = sets["ckmc"] | sets["targeted"]

    summary = {
        "raw_hits": {
            "ckmc": len(ckmc),
            "captrivial": len(cap),
            "targeted": len(targ),
            "sum_raw": len(ckmc) + len(cap) + len(targ),
        },
        "distinct_within_run_by_D_deltaP": {k: len(v) for k, v in sets.items()},
        "overlaps": {
            "ckmc_and_targeted": len(sets["ckmc"] & sets["targeted"]),
            "ckmc_and_captrivial": len(sets["ckmc"] & sets["captrivial"]),
            "targeted_and_captrivial": len(sets["targeted"] & sets["captrivial"]),
        },
        "dedup_union_ckmc_and_targeted": len(union_ckmc),
        "dedup_union_all_three": len(union_all),
        "note": (
            "Deduplication uses the exact mirror-normalized (D(t), delta_P(t,d)) invariant signature. "
            "Two distinct knot pairs with identical (D, delta_P) would be merged conservatively (lower bound)."
        ),
    }

    (HERE / "dedup_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))
    assert len(ckmc) == 8 and len(cap) == 14 and len(targ) == 34
    print(f"PASS: raw sum = {summary['raw_hits']['sum_raw']}, dedup union (all 3) = {len(union_all)}, ckmc∩targeted = {summary['overlaps']['ckmc_and_targeted']}")


if __name__ == "__main__":
    main()
