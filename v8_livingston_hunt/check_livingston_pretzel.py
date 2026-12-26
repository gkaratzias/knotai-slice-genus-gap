"""Tests Prof. Charles Livingston's specific 5-strand pretzel family:
  K0 = P(3, -3, 7, 5, -5)   (claimed genus 2 and slice)
  K1 = P(3, 5, -3, -5, 7)
plus all distinct cyclic/mutation permutations of (3, -3, 5, -5, 7).

Uses SnapPy + knot_floer_homology with TRUE (a, m) grading order.
"""
from itertools import permutations
import snappy


def alex_and_det_from_hfk(ranks: dict) -> tuple[str, int]:
    coeffs: dict[int, int] = {}
    for (a, m), rk in ranks.items():
        ai, mi, rki = int(a), int(m), int(rk)
        sgn = 1 if (mi % 2 == 0) else -1
        coeffs[ai] = coeffs.get(ai, 0) + sgn * rki
    coeffs = {a: c for a, c in coeffs.items() if c != 0}
    if not coeffs:
        return "0", 0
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
    return " ".join(terms).lstrip("+"), det


def pretzel_link(params: tuple[int, ...]) -> snappy.Link:
    # SnapPy's Link('P(...)') or spherogram Pretzel link constructor via braid/rational tangles
    # Actually spherogram has a direct RationalTangle / Link builder!
    from spherogram import Link
    from spherogram.links.tangles import RationalTangle
    t = RationalTangle(1, params[0])
    for p in params[1:]:
        t = t + RationalTangle(1, p)
    return t.numerator_closure()


def canonical_cyclic(p: tuple[int, ...]) -> tuple[int, ...]:
    # Equivalence up to cyclic rotation and reversal (same knot isotopy class)
    n = len(p)
    forms = []
    for s in (p, p[::-1]):
        for i in range(n):
            forms.append(s[i:] + s[:i])
    return min(forms)


def main():
    base = (3, -3, 7, 5, -5)
    target = (3, 5, -3, -5, 7)

    # Generate all distinct pretzel knots up to rotation & reversal
    seen = {}
    for perm in permutations(base):
        c = canonical_cyclic(perm)
        if c not in seen:
            seen[c] = perm

    print(f"Total distinct permutations of P{base} (up to rotation/reversal): {len(seen)}")
    print("Note: checking whether K0 = P(3,-3,7,5,-5) and K1 = P(3,5,-3,-5,7) are isometric or differ!\n")

    special = {
        canonical_cyclic(base): "K0: P(3,-3,7,5,-5) [Livingston slice]",
        canonical_cyclic(target): "K1: P(3,5,-3,-5,7) [Livingston target]",
    }

    records = []
    for c in sorted(seen.keys()):
        L = pretzel_link(c)
        comps = len(L.link_components)
        M = L.exterior()
        try:
            vol = float(M.volume())
        except Exception:
            vol = None
        m0 = M.copy()
        m0.dehn_fill((0, 1))
        try:
            vol0 = float(m0.volume())
        except Exception:
            vol0 = None

        h = L.knot_floer_homology()
        rk = h["ranks"]
        a0 = sum(v for (a, m), v in rk.items() if int(a) == 0)
        m0_rk = sum(v for (a, m), v in rk.items() if int(m) == 0)
        alex, det = alex_and_det_from_hfk(rk)
        rec = {
            "params": c,
            "label": special.get(c, ""),
            "comps": comps,
            "vol": round(vol, 8) if vol is not None else None,
            "vol0": round(vol0, 8) if vol0 is not None else None,
            "det": det,
            "alex": alex,
            "g3": int(h["seifert_genus"]),
            "tau": int(h["tau"]),
            "nu": int(h["nu"]),
            "eps": int(h["epsilon"]),
            "total_rank": int(h["total_rank"]),
            "a0": int(a0),
            "m0": int(m0_rk),
            "fibered": bool(h.get("fibered", False)),
            "M": M,
        }
        records.append(rec)
        tag = f"  <-- {rec['label']}" if rec["label"] else ""
        print(
            f"P{str(c):<20} comps={comps} vol={rec['vol']} vol0={rec['vol0']} "
            f"det={det} g3={rec['g3']} tau={rec['tau']} nu={rec['nu']} eps={rec['eps']} "
            f"rk={rec['total_rank']} a0={a0} m0={m0_rk} fib={rec['fibered']}{tag}"
        )

    # Check K0 vs K1 and pairwise isometries
    print("\n--- Exact Isometry Check vs K0 = P(3,-3,7,5,-5) ---")
    k0_rec = next(r for r in records if r["params"] == canonical_cyclic(base))
    k1_rec = next(r for r in records if r["params"] == canonical_cyclic(target))
    print("K0 alex:", k0_rec["alex"])
    print("K1 alex:", k1_rec["alex"])
    for r in records:
        if r["params"] == k0_rec["params"]:
            continue
        try:
            isom = bool(k0_rec["M"].is_isometric_to(r["M"]))
        except Exception as e:
            isom = f"ERR:{e}"
        print(f"  isom(K0, P{r['params']}) = {isom} | same_alex={k0_rec['alex'] == r['alex']}")


if __name__ == "__main__":
    main()
