"""1) Check P(2, 3, -5, -5) vs P(2, -5, 3, -5) exact delta slices.
2) Check T(2, -3) + T(2, -3)*R(1, k) and T(2, -3) + T(3, -5)*R(p, q) for VARIOUS slopes p/q!
   Specifically test if ANY slope p/q gives m(-1) < 4 or d-dependence!
3) Check ALL 4-strand Conway mutants of THICKNESS >= 2!
   Wait: earlier T(-3,5)+B3[1,2,1,2,1,2,1,2,1,2,1] had TH=(2,2) and d^2 cancelled completely!
   Try MORE thick knots:
   - Take T(2, -3) + T_2 where T_2 is a 3-braid or 4-braid or pretzel sum with TH >= 2 (e.g. T(3,7) core + 1 crossing,
     OR T(2, -3) + T(3, -5) + T(3, -5) + ... wait: connected sum of tangles!).
   - Also check T(2, -3) #_4 T(3, -5) with a 2-crossing clasp (Wait: T(p1,p2) * R(2,1) + T(p3,p4) * R(2,1))!
4) Check HF(i_1(0/1; 4,1), i_1(p/q; ...)) for p/q = 0/1 (L=16), 1/1 (L=12), 1/2 (L=12) in our exact peculiar calculator!
"""
import sympy as sp
from spherogram.links.tangles import RationalTangle
from peculiar_pairing import build_irrat_0_1
from compute_mor import make_mod, compute_hf

t, d = sp.symbols('t d')
T = lambda n: RationalTangle(1, n)
R = lambda p, q: RationalTangle(p, q)

def show_pair(nm, L1, L2):
    L1.simplify('basic'); L2.simplify('basic')
    if len(L1.link_components) != 1 or len(L2.link_components) != 1:
        return
    if len(L1.crossings) > 22:
        return
    h1 = L1.knot_floer_homology(); h2 = L2.knot_floer_homology()
    b1, b2 = {}, {}
    for (a, m), v in h1['ranks'].items():
        b1[int(m)-int(a)] = b1.get(int(m)-int(a), 0) + int(v)*t**int(a)
    for (a, m), v in h2['ranks'].items():
        b2[int(m)-int(a)] = b2.get(int(m)-int(a), 0) + int(v)*t**int(a)
    p1 = sp.expand(sum(v * d**k for k, v in b1.items()))
    p2 = sp.expand(sum(v * d**k for k, v in b2.items()))
    diff = sp.expand(p1 - p2)
    if diff == 0:
        return
    terms = sp.Add.make_args(diff)
    mt = min(tm.as_coeff_exponent(t)[1] for tm in terms)
    md = min(tm.as_coeff_exponent(d)[1] for tm in terms)
    sh = sp.expand(diff * t**(-mt) * d**(-md))
    dt1 = sp.expand(sh.subs(d, 1))
    pt = sp.Poly(dt1, t); m1 = 0
    while pt.eval(-1) == 0: pt = pt.quo(sp.Poly(t+1, t)); m1 += 1
    qd = sp.Poly(sh, d)
    ddep = (qd.eval(-1) != 0) or (d in sp.simplify(qd.quo(sp.Poly(d+1, d)).as_expr()).free_symbols)
    th1 = max(b1) - min(b1)
    flag = " *** COUNTEREXAMPLE! ***" if m1 < 4 else ""
    print(f"  {nm}: nc={len(L1.crossings)} g=({h1['seifert_genus']},{h2['seifert_genus']}) TH={th1} d=({min(b1)},{max(b1)}) d_dep={ddep} m(-1)={m1}{flag}")
    print(f"     diff = {sp.factor(sh)}")
    if nm.startswith("P(2,3,-5,-5)") or nm.startswith("P(2,3,-5,-3)") or ddep or th1 >= 2 or m1 < 4:
        for dd in sorted(set(b1)|set(b2)):
            print(f"     d={dd}: L1={sp.factor(b1.get(dd,0))} | L2={sp.factor(b2.get(dd,0))}")

print("=== 1. P(2,3,-5,-5) exact slices ===")
show_pair("P(2,3,-5,-5)", (T(2)+T(3)+T(-5)+T(-5)).numerator_closure(), (T(2)+T(-5)+T(3)+T(-5)).numerator_closure())

print("\n=== 2. T(2,-3) + T(3,-5)*R(p,q) and T(2,-3) + T(2,-3)*R(p,q) for various slopes ===")
for p, q in [(1,1), (1,-1), (1,2), (1,-2), (2,1), (-2,1), (1,3), (1,-3), (2,3), (-2,3), (3,2), (-3,2), (3,1), (-3,1), (1,4), (1,-4)]:
    for nm, t2 in [("T(2,-3)", T(2)+T(-3)), ("T(3,-5)", T(3)+T(-5))]:
        t1 = T(2) + T(-3)
        L1 = (t1 + (t2 * R(p, q))).numerator_closure()
        L2 = (t1.rotate(2) + (t2 * R(p, q))).numerator_closure()
        try:
            show_pair(f"T(2,-3)+{nm}*R({p},{q})", L1, L2)
        except Exception:
            pass
        # Also try rotating t2 by 1 (90 deg)!
        L1b = (t1 + (t2.rotate(1) + R(p, q))).numerator_closure()
        L2b = (t1.rotate(2) + (t2.rotate(1) + R(p, q))).numerator_closure()
        try:
            show_pair(f"T(2,-3)+({nm}.r1+R({p},{q}))", L1b, L2b)
        except Exception:
            pass

print("\n=== 3. Exact peculiar module check: HF(i1(0/1; 4,1), i1(0/1; ...)) at L=16, and i1(0/1) vs i1(1/1) ===")
# Build i_1(1/1; 1,3) and i_1(1/1; 2,4) on R^2 \ Z^2!
# Line y = x (slope 1/1) passes through (0,0)=2 and (1,1)=4! So pair (2,4)!
# Line y = x + 1 passes through (0,1)=1 and (1,2)~(1,0)=3! So pair (1,3)!
def build_irrat_1_1(y_offset):
    # Push-off of y = x + y_offset with period 4 in x (2n=2 intervals per side, n=1):
    # Lattice points along line: (k, k+y_offset) for k=0,1,2,3,4.
    # Cross line UP (from below-right to above-left) at k=0.5 (inside [0,1]x[y_off, y_off+1]),
    # go above-left for k in (0.5, 2.5): crosses vertical x=1, horiz y=1+y_off, vertical x=2, horiz y=2+y_off!
    # Cross line DOWN at k=2.5 (inside [2,3]x[y_off+2, y_off+3]),
    # go below-right for k in (2.5, 4.5): crosses horiz y=3+y_off, vertical x=3, horiz y=4+y_off, vertical x=4!
    # Wait: even simpler! Trace exact crossings of unit grid by a piecewise linear curve:
    #   From (0.5, 0.5-eps) -> (2.5, 2.5-eps) [wait: crosses (1,1-eps), (1+eps,1), (2,2-eps), (2+eps,2)]
    #   and cross line at (0.5, 0.5) and (2.5, 2.5) -- those crossings are INSIDE a square (no grid edge crossed!).
    #   So crossing sequence is:
    #   Start in square [0,1]x[y0,y0+1] (just below-right, going above-left around (1, y0+1)):
    #     actually going from (0.5, y0+0.5+eps) to (2.5, y0+2.5+eps):
    #       1. horiz y=y0+1 at x=1-eps -> site(H, y0+1)
    #       2. vert  x=1    at y=y0+1+eps -> site(V, 1)
    #       3. horiz y=y0+2 at x=2-eps -> site(H, y0+2)
    #       4. vert  x=2    at y=y0+2+eps -> site(V, 2)
    #     crosses y=x+y0 inside [2,3]x[y0+2, y0+3] (same face!)
    #     then going from (2.5, y0+2.5-eps) to (4.5, y0+4.5-eps):
    #       5. vert  x=3    at y=y0+3-eps -> site(V, 3)
    #       6. horiz y=y0+3 at x=3+eps -> site(H, y0+3)
    #       7. vert  x=4    at y=y0+4-eps -> site(V, 4)
    #       8. horiz y=y0+4 at x=4+eps -> site(H, y0+4)
    y0 = y_offset
    def V(x): return 0 if x % 2 == 0 else 2
    def H(y): return 3 if y % 2 == 1 else 1
    def F(x, y): return 'F' if (x + y) % 2 == 0 else 'B'
    # list of (site, face_after)
    pts = [
        (H(y0+1), F(0, y0+1)),  # crossed from [0,1]x[y0,y0+1] to [0,1]x[y0+1,y0+2]
        (V(1),    F(1, y0+1)),  # into [1,2]x[y0+1,y0+2]
        (H(y0+2), F(1, y0+2)),  # into [1,2]x[y0+2,y0+3]
        (V(2),    F(2, y0+2)),  # into [2,3]x[y0+2,y0+3]  -- crosses line inside [2,3]x[y0+2,y0+3]!
        (V(3),    F(3, y0+2)),  # into [3,4]x[y0+2,y0+3]
        (H(y0+3), F(3, y0+3)),  # into [3,4]x[y0+3,y0+4]
        (V(4),    F(4, y0+3)),  # into [4,5]x[y0+3,y0+4]
        (H(y0+4), F(4, y0+4)),  # into [4,5]x[y0+4,y0+5] ~ [0,1]x[y0,y0+1]!
    ]
    N = len(pts)
    sites = [p[0] for p in pts]
    segs = [(i, (i+1)%N, pts[i][1]) for i in range(N)]
    return N, sites, segs

# Matching 1->3, 2->4 (s={1:1, 3:-1, 2:1, 4:-1}) allows BOTH 0/1 and 1/1!
sg_d = {1: 1, 3: -1, 2: 1, 4: -1}
i1_41_d = make_mod(build_irrat_0_1(1, (4,1)), sg_d)
i1_23_d = make_mod(build_irrat_0_1(1, (2,3)), sg_d)
i1_24_d = make_mod(build_irrat_1_1(0), sg_d)  # pair (2,4)
i1_13_d = make_mod(build_irrat_1_1(1), sg_d)  # pair (1,3)
print("  HF(i1(0/1;4,1), i1(0/1;4,1)) L=16 =", compute_hf(i1_41_d, i1_41_d, sg_d, max_delta_len=16))
print("  HF(i1(0/1;4,1), i1(0/1;2,3)) L=16 =", compute_hf(i1_41_d, i1_23_d, sg_d, max_delta_len=16))
print("  HF(i1(0/1;4,1), i1(1/1;2,4)) L=12 =", compute_hf(i1_41_d, i1_24_d, sg_d, max_delta_len=12))
print("  HF(i1(0/1;4,1), i1(1/1;1,3)) L=12 =", compute_hf(i1_41_d, i1_13_d, sg_d, max_delta_len=12))
print("  HF(i1(0/1;2,3), i1(1/1;2,4)) L=12 =", compute_hf(i1_23_d, i1_24_d, sg_d, max_delta_len=12))
print("  HF(i1(0/1;2,3), i1(1/1;1,3)) L=12 =", compute_hf(i1_23_d, i1_13_d, sg_d, max_delta_len=12))
# ALSO check diff of same vs opp!
print("  DIFF i1(0/1) vs i1(1/1):", sp.expand(compute_hf(i1_41_d, i1_24_d, sg_d, 12) - compute_hf(i1_41_d, i1_13_d, sg_d, 12)))
# And check matching 1->3, 2->4 with s1=1, s3=-1, s2=-1, s4=1 (opposite orientations on diagonals)!
sg_d2 = {1: 1, 3: -1, 2: -1, 4: 1}
# Notice 1/1 in sg_d2 has s2+s4 = 0, s1+s3 = 0, 0/1 has s1+s4=2 != 0! Wait, check s={1:1,2:1,3:-1,4:-1}:
# s1+s4=0, s2+s3=0, s1+s3=0, s2+s4=0! That's sg_d!
