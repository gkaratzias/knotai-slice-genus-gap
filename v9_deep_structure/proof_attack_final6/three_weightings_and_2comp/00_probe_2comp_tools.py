"""Probe what SnapPy and .venv packages can compute for 2-component links."""
import importlib.metadata
import snappy

L = snappy.Link("L2a1")
print("Link: L2a1, ncomp =", len(L.link_components))

candidates = [
    ("L.alexander_polynomial()", lambda: L.alexander_polynomial()),
    ("L.alexander_polynomial(multivar=False)", lambda: L.alexander_polynomial(multivar=False)),
    ("L.alexander_polynomial(multivar=True)", lambda: L.alexander_polynomial(multivar=True)),
    ("L.exterior().alexander_polynomial()", lambda: L.exterior().alexander_polynomial()),
    ("L.exterior().fundamental_group()", lambda: L.exterior().fundamental_group()),
    ("L.exterior().homology()", lambda: L.exterior().homology()),
    ("L.signature()", lambda: L.signature()),
    ("L.knot_floer_homology()", lambda: L.knot_floer_homology()),
    ("L.jones_polynomial()", lambda: L.jones_polynomial()),
    ("L.seifert_matrix()", lambda: L.seifert_matrix()),
    ("L.linking_matrix()", lambda: L.linking_matrix()),
    ("L.linking_number()", lambda: L.linking_number()),
    ("L.morse_number()", lambda: L.morse_number()),
    ("L.whitehead_double", lambda: None),
]

for label, fn in candidates:
    if label == "L.whitehead_double":
        continue
    try:
        res = fn()
        print(f"  [OK]   {label}: {repr(res)[:160]}")
    except Exception as e:
        print(f"  [FAIL] {label}: {type(e).__name__}: {e}")

print("\nLink methods matching keywords:")
kws = ("alex", "floer", "hfk", "hfl", "sig", "jones", "kh", "grid", "conway", "hom", "pol", "tors", "seif", "link", "braid", "det", "fox", "wirtinger", "pd", "dt")
print(" ", [m for m in dir(L) if any(k in m.lower() for k in kws)])

print("\nManifold methods matching keywords:")
M = L.exterior()
print(" ", [m for m in dir(M) if any(k in m.lower() for k in ("alex", "floer", "hfk", "hfl", "hom", "pol", "tors", "fund", "abel", "cover", "det", "fox"))])

print("\nTry knot_floer_homology module directly:")
try:
    import knot_floer_homology
    print("  knot_floer_homology attrs:", dir(knot_floer_homology))
except Exception as e:
    print("  [FAIL] import knot_floer_homology:", type(e).__name__, e)

print("\nTry snappy.Manifold.alexander_polynomial:")
try:
    print("  help:", M.alexander_polynomial.__doc__[:200] if M.alexander_polynomial.__doc__ else None)
except Exception as e:
    print("  [FAIL]", e)

print("\nInstalled packages in .venv:")
pkgs = sorted(f"{d.metadata['Name']}=={d.version}" for d in importlib.metadata.distributions())
for p in pkgs:
    print(" ", p)
