"""Step 1 attempt: homology-level midpoint via Mor / HF pairings.

Result: the naive HF pairing of the D(tau) output is NOT well defined.

`D(tau)` produces `F_34(tau(curve))`, a type D structure over the quotient
`A_34 = A_4/(p_3=q_4=0)`.  The library reference modules `r(p/q)` (and the
full reference curves `b_n`, `d_n`) live over `A_4`.  Pairing the F_34 quotient
directly with an A_4 module gives acyclic complexes (HF = 0) -- this is an
artifact of mixing algebras, not a curve invariant.

What is verified here:
  1. Our paper-to-library converter is exact: the b_1 A_4 lift converts back to
     the library's `build_bn(1)` arrow-for-arrow (d2 equal, aw shifted by a
     constant).
  2. `HF(r(1/0), b_1 lift)` is nonzero, while `HF(r(1/0), tau(b_1) F_34 output)`
     is 0; `HF(tau(b_1), tau(b_1))` and `HF(tau(b_1), tau(d_1))` are nonzero.
     So the F_34 modules are not null, they simply cannot be paired with full
     A_4 modules.

Proper continuation: reconstruct the full A_4 module of tau(curve) (inverse of
F_34 on curves) or pair both sides after quotienting to A_34.
"""
from __future__ import annotations

import importlib.util
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
AUDIT = ROOT / "v9_deep_structure" / "counterexamples_and_audit"
sys.path.insert(0, str(AUDIT))

from test_zibrowius_pairing import build_bn, build_dn, build_r0, check_curved_type_d
from verify_all_mor import compute_mor_exact_stable, fmt
from verify_transverse_det2 import build_r_pq_fixed
from verify_lemma_B_and_det2 import check_curved_undirected
from verify_exact_dichotomy import VW, vec2

spec = importlib.util.spec_from_file_location("m01", HERE / "01_full_reduction_midpoint.py")
m01 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m01)


def paper_to_lib(label):
    if label == "1":
        return None
    t = label[0]
    L = len(label) - 1
    f = int(label[1])
    s = (f - 2) % 4 if t == "p" else (f - 1) % 4
    el = (s, t, L)
    assert m01.paper_label(el) == label
    return el


def to_library(gens, arrows, w):
    keys = list(gens.keys())
    idx = {k: i for i, k in enumerate(keys)}
    idems = [gens[k]["idem"] for k in keys]
    aw = {i: -m01.phi_w(gens[k]["alex"], w) for i, k in enumerate(keys)}
    d2 = {i: -2 * gens[k]["delta"] for i, k in enumerate(keys)}
    library_arrows = []
    for (u, v), labels in arrows.items():
        for lab in labels:
            el = paper_to_lib(lab)
            if el is None:
                el = (idems[idx[v]], "e", 0)
            library_arrows.append((idx[v], idx[u], el))
    for u, v, el in library_arrows:
        assert el[0] == idems[u]
        from test_zibrowius_pairing import alg_dst
        assert alg_dst(el) == idems[v]
        assert d2[v] == d2[u] + 2 - el[2]
    return idems, library_arrows, d2, aw


def build_lib_for_curve(kind, w):
    if kind in ("ref_b", "ref_d", "ref_r"):
        name = {"ref_b": "b", "ref_d": "d", "ref_r": "r1"}[kind]
        gens, rev, _ = m01.build_lift(name, 1)
        arrows = {}
        for u, v, lab in rev:
            arrows.setdefault((u, v), []).append(lab)
    else:
        name = {"tau_b": "b", "tau_d": "d", "tau_r": "r1"}[kind]
        gens, arrows = m01.tensor_and_reduce(name)
    return to_library(gens, arrows, w)


def main():
    w = (1, -1, 1, -1)  # w_D

    print("=== 1. Converter validation: b_1 lift -> library build_bn(1) ===")
    gens, rev, _ = m01.build_lift("b", 1)
    arrows = {}
    for u, v, lab in rev:
        arrows.setdefault((u, v), []).append(lab)
    idems, larrows, d2, aw = to_library(gens, arrows, w)
    lib_idems, lib_arrows = build_bn(1)
    same_idems = idems == lib_idems
    same_arrows = Counter(larrows) == Counter(lib_arrows)
    lib_d2, lib_aw = check_curved_type_d("b1", lib_idems, lib_arrows, alex_weights=w)
    aw_shifts = {aw[k] - lib_aw[k] for k in aw}
    d2_shifts = {d2[k] - lib_d2[k] for k in d2}
    print(f"  idems equal: {same_idems}; arrows equal: {same_arrows}; "
          f"d2 up to constant {d2_shifts}; aw up to constant {aw_shifts}")
    assert same_idems and same_arrows and len(d2_shifts) == 1 and len(aw_shifts) == 1

    print("\n=== 2. Pairings (w_D) ===")
    mods = {}
    for kind in ["ref_b", "tau_b", "tau_d", "ref_r"]:
        mods[kind] = build_lib_for_curve(kind, w)
    r_idems, r_arrows = build_r_pq_fixed(1, 0)
    rd2, raw = check_curved_undirected("r(1/0)", r_idems, r_arrows, w)

    tests = [
        ("ref_b", "r(1/0)", lambda: compute_mor_exact_stable(*mods["ref_b"], r_idems, r_arrows, rd2, raw, max_len=14, alex_weights=w)),
        ("tau_b", "r(1/0)", lambda: compute_mor_exact_stable(*mods["tau_b"], r_idems, r_arrows, rd2, raw, max_len=14, alex_weights=w)),
        ("tau_b", "ref_b", lambda: compute_mor_exact_stable(*mods["tau_b"], *mods["ref_b"], max_len=14, alex_weights=w)),
        ("tau_b", "tau_b", lambda: compute_mor_exact_stable(*mods["tau_b"], *mods["tau_b"], max_len=14, alex_weights=w)),
        ("tau_b", "tau_d", lambda: compute_mor_exact_stable(*mods["tau_b"], *mods["tau_d"], max_len=14, alex_weights=w)),
        ("ref_r", "tau_b", lambda: compute_mor_exact_stable(*mods["ref_r"], *mods["tau_b"], max_len=14, alex_weights=w)),
    ]
    for a, b, fn in tests:
        st, _, _ = fn()
        print(f"  HF({a}, {b}) = {fmt(st)}")

    print("\n=== CONCLUSION ===")
    print("  The F_34 output modules are not null, but pairing them with full A_4")
    print("  modules (r(p/q), reference curves) gives 0: the pairing is not defined")
    print("  across the quotient A_34.  A genuine homology-level midpoint test needs")
    print("  the full A_4 module of tau(curve) (inverse of F_34 on curves) or a")
    print("  pairing carried out over A_34.  Left as the next technical step.")


if __name__ == "__main__":
    main()
