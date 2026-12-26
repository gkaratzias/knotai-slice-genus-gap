"""Checks the TRUE (a, m) ordering on Conway 11n_34/11n_42 and the 106 <=13c mutant pairs:
Compares HFK_{A=0} (a == 0, key[0]) vs HFK_{M=0} (m == 0, key[1])!
"""
import json
from pathlib import Path
from scipy.stats import mannwhitneyu
import snappy

ROOT = Path(__file__).resolve().parents[1]
v7_res = ROOT / "v7_open_problems" / "results"
print("v7 results files:", [p.name for p in v7_res.glob("*")])

# Quick check on Conway vs KT
for nm in ("11n34", "11n42", "11n45", "11n39"):
    h = snappy.Link(nm).knot_floer_homology()
    rk = h["ranks"]
    a0 = sum(v for (a, m), v in rk.items() if a == 0)
    m0 = sum(v for (a, m), v in rk.items() if m == 0)
    a_span = max(k[0] for k in rk) - min(k[0] for k in rk)
    m_span = max(k[1] for k in rk) - min(k[1] for k in rk)
    print(f"{nm}: g3={h['seifert_genus']} | total_rk={h['total_rank']} | TRUE a0={a0} | TRUE m0={m0} | a_span={a_span} | m_span={m_span}")
    print(f"   sample ranks: {sorted(rk.items())[:5]} ... {sorted(rk.items())[-5:]}")

# Load the 106 mutant pairs if saved
law_file = v7_res / "mutant_hfk_law.json"
if law_file.exists():
    d = json.loads(law_file.read_text(encoding="utf-8"))
    print("\nKeys in mutant_hfk_law.json:", list(d.keys()))
    rows = d.get("pairs") or d.get("dg3_pos_pairs") or []
    print(f"Found {len(rows)} pairs in json")
    if rows:
        print("Sample row:", rows[0])
