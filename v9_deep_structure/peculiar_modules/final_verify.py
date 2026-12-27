import sympy as sp
from peculiar_pairing import build_irrat_0_1
from compute_mor import build_rational, make_mod, compute_hf
from check_slope_2_1 import build_irrat

sg_h = {1: 1, 4: -1, 2: 1, 3: -1}  # 1->4, 2->3
r21 = make_mod(build_rational(2, 1), sg_h)
r01 = make_mod(build_rational(0, 1), sg_h)
i1_01_41 = make_mod(build_irrat(0, 1, 1, 0, 1), sg_h)
i1_01_23 = make_mod(build_irrat(0, 1, 1, 0, 0), sg_h)
i2_01_41 = make_mod(build_irrat(0, 1, 2, 0, 1), sg_h)
i2_01_23 = make_mod(build_irrat(0, 1, 2, 0, 0), sg_h)
i1_21_14 = make_mod(build_irrat(2, 1, 1, 0, 1), sg_h)
i1_21_23 = make_mod(build_irrat(2, 1, 1, 0, 0), sg_h)
i2_21_14 = make_mod(build_irrat(2, 1, 2, 0, 1), sg_h)
i2_21_23 = make_mod(build_irrat(2, 1, 2, 0, 0), sg_h)

print("=== 1. r(2/1) vs i1(0/1; 4,1) and i1(0/1; 2,3) (L=12) ===")
p1 = compute_hf(r21, i1_01_41, sg_h, 12)
p2 = compute_hf(r21, i1_01_23, sg_h, 12)
print("  HF(r(2/1), i1(0/1;4,1)) =", p1)
print("  HF(r(2/1), i1(0/1;2,3)) =", p2)
print("  DIFF =", sp.expand(p1 - p2))

print("\n=== 2. i2(0/1; 4,1) vs i1(2/1; 1,4) and i1(2/1; 2,3) (L=10) ===")
q1 = compute_hf(i2_01_41, i1_21_14, sg_h, 10)
q2 = compute_hf(i2_01_41, i1_21_23, sg_h, 10)
print("  DIFF (i2(0/1) vs i1(2/1)) =", sp.expand(q1 - q2))

print("\n=== 3. i1(0/1; 4,1) vs i2(0/1; 4,1) and i3(0/1; 4,1) (L=10) ===")
i3_01_41 = make_mod(build_irrat(0, 1, 3, 0, 1), sg_h)
i3_01_23 = make_mod(build_irrat(0, 1, 3, 0, 0), sg_h)
print("  HF(i1, i3 same) =", compute_hf(i1_01_41, i3_01_41, sg_h, 10))
print("  HF(i1, i3 opp)  =", compute_hf(i1_01_41, i3_01_23, sg_h, 10))
print("  HF(i2, i3 same) =", compute_hf(i2_01_41, i3_01_41, sg_h, 10))
print("  HF(i2, i3 opp)  =", compute_hf(i2_01_41, i3_01_23, sg_h, 10))

print("\n=== 4. Verify algebraic factorization of all 7 Q_L(t) ===")
t, d = sp.symbols('t d')
# Check 11n34 - 11n42, P(4,3,-3,-3), P(2,3,-5,-3), 13n3723, K14n1681, K14n4056
for nm, expr in [
    ("Q=1", 1),
    ("Q=2", 2),
    ("Q=3", 3),
    ("Q=t+t^-1", t + t**(-1)),
    ("Q=t+1+t^-1", t + 1 + t**(-1)),
    ("Q=t+2+t^-1", t + 2 + t**(-1)),
    ("Q=t+3+t^-1", t + 3 + t**(-1)),
]:
    full = sp.expand((1 + d) * (t - 2 + t**(-1)) * (t + 2 + t**(-1))**2 * expr)
    print(f"  {nm:12s}: (t+1)^4 * (t-1)^2 * (1+d) * Q -> at t=-1, Q(-1)={sp.expand(expr).subs(t, -1) if hasattr(expr, 'subs') else expr}")

print("\n=== 5. Check Conway/KT D_0(t) in terms of f1, f2 ===")
f1 = t
f2 = t + 1
print("  11n34 d=1 predicted:", sp.expand((f1*f2 + f1.subs(t,1/t)*f2.subs(t,1/t)) * (t + 2 + 1/t)))
print("  11n42 d=1 predicted:", sp.expand((f1*f2.subs(t,1/t) + f1.subs(t,1/t)*f2) * (t + 2 + 1/t)))
print("  diff predicted:     ", sp.factor(sp.expand((f1 - f1.subs(t,1/t))*(f2 - f2.subs(t,1/t))*(t + 2 + 1/t))))

# Check if T(2,-3) + T(2,-3)*R(2,1) matches (11n34/11n42) or another f2!
import snappy
for nm, L in [('11n34', snappy.Manifold('11n34').link()), ('11n42', snappy.Manifold('11n42').link())]:
    h = L.knot_floer_homology()
    d1 = sp.expand(sum(int(v)*t**int(a) for (a,m),v in h['ranks'].items() if int(m)-int(a)==1))
    print(f"  actual {nm} d=1:    {d1}")

# Also check T(2,-3) + T(2,-3)*R(2,1) actual d=0, -1 slices!
from spherogram.links.tangles import RationalTangle
T = lambda n: RationalTangle(1, n); R = lambda p, q: RationalTangle(p, q)
for nm, L in [
    ('T23+T23R21', ((T(2)+T(-3)) + ((T(2)+T(-3))*R(2,1))).numerator_closure()),
    ('mut', ((T(2)+T(-3)).rotate(2) + ((T(2)+T(-3))*R(2,1))).numerator_closure()),
]:
    L.simplify('basic'); h = L.knot_floer_homology()
    print(f"  actual {nm} (g={h['seifert_genus']}, rk={h['total_rank']}):")
    for dd in sorted({int(m)-int(a) for (a,m) in h['ranks']}):
        p = sp.expand(sum(int(v)*t**int(a) for (a,m),v in h['ranks'].items() if int(m)-int(a)==dd))
        print(f"    d={dd}: {p}  |  {sp.factor(p)}")
