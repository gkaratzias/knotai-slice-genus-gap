from spherogram.links.tangles import RationalTangle
import sympy as sp

t, d = sp.symbols('t d')

def hfk_poly(h):
    p = sp.Integer(0)
    by_d = {}
    for (a, m), v in h['ranks'].items():
        dd = int(m) - int(a)
        a = int(a)
        v = int(v)
        p += v * t**a * d**dd
        by_d.setdefault(dd, {})[a] = by_d.get(dd, {}).get(a, 0) + v
    return sp.expand(p), by_d

def analyze_pair(label, L1, L2, max_nc=25):
    L1.simplify('basic')
    L2.simplify('basic')
    if len(L1.link_components) != 1 or len(L2.link_components) != 1:
        return None
    if len(L1.crossings) > max_nc:
        return None
    h1 = L1.knot_floer_homology()
    h2 = L2.knot_floer_homology()
    p1, b1 = hfk_poly(h1)
    p2, b2 = hfk_poly(h2)
    diff = sp.expand(p1 - p2)
    if diff == 0:
        return ('ZERO', 0, 0, '')
    mirrored = False
    if sp.expand(p1.subs(t, 1) - p2.subs(t, 1)) != 0:
        p2m = sp.expand(p2.subs(d, d**(-1)))
        if sp.expand(p1.subs(t, 1) - p2m.subs(t, 1)) == 0:
            p2 = p2m
            diff = sp.expand(p1 - p2)
            mirrored = True
    th1 = max(b1) - min(b1)
    th2 = max(b2) - min(b2)
    terms = sp.Add.make_args(diff)
    min_t = min(tm.as_coeff_exponent(t)[1] for tm in terms)
    min_d = min(tm.as_coeff_exponent(d)[1] for tm in terms)
    shifted = sp.expand(diff * t**(-min_t) * d**(-min_d))
    fac = sp.factor(shifted)
    dt1 = sp.expand(shifted.subs(d, 1))
    poly_t = sp.Poly(dt1, t)
    m_tp1 = 0
    while poly_t.eval(-1) == 0:
        poly_t = poly_t.quo(sp.Poly(t + 1, t))
        m_tp1 += 1
    poly_t2 = sp.Poly(dt1, t)
    m_tm1 = 0
    while poly_t2.eval(1) == 0:
        poly_t2 = poly_t2.quo(sp.Poly(t - 1, t))
        m_tm1 += 1
    # check if (d+1) divides shifted and quotient is independent of d
    d_dep = False
    q_d = sp.Poly(shifted, d)
    if q_d.eval(-1) == 0:
        qq = sp.simplify(q_d.quo(sp.Poly(d + 1, d)).as_expr())
        if d in qq.free_symbols:
            d_dep = True
    else:
        d_dep = True
    flag = " *** COUNTEREXAMPLE ***" if m_tp1 < 4 else ""
    flag2 = " [THICK>=2!]" if max(th1, th2) >= 2 else ""
    print(f"{label}: nc={len(L1.crossings)} g3=({h1['seifert_genus']},{h2['seifert_genus']}) rk={h1['total_rank']} th=({th1},{th2}) d={min(b1)}..{max(b1)} mir={mirrored} d_dep={d_dep}{flag2}{flag}")
    print(f"   m(-1)={m_tp1} m(1)={m_tm1} | {fac}")
    return (label, max(th1, th2), m_tp1, str(fac))

T = lambda n: RationalTangle(1, n)
R = lambda p, q: RationalTangle(p, q)

print("=== A. 4-strand Pretzel: vary p=2,4,6,8 and mixed signs ===")
for p, q, r, s in [
    (2, 3, -3, -3), (2, 3, -5, -3), (4, 3, -5, -3), (6, 3, -5, -3), (8, 3, -5, -3),
    (2, 3, -5, 3), (2, 3, -5, 5), (2, 3, -5, 7), (4, 3, -5, 3), (4, 3, -5, 5),
    (2, 3, 5, -3), (2, 3, 5, -5), (2, 3, 5, -7),
    (4, 3, -3, -3), (6, 3, -3, -3),
    (2, 5, -3, -5), (2, 3, -7, 3), (2, 3, -7, 5),
    (2, 3, -3, 3), (2, 3, -3, 5),
    (2, -3, -5, -7),
]:
    L1 = (T(p) + T(q) + T(r) + T(s)).numerator_closure()
    L2 = (T(p) + T(r) + T(q) + T(s)).numerator_closure()
    res = analyze_pair(f"P({p},{q},{r},{s})", L1, L2)
    if res and res[0] == 'ZERO':
        print(f"P({p},{q},{r},{s}): ZERO diff")

print("\n=== B. 4-strand Montesinos mutants (rational tangles with |p|>=2) ===")
mont_cases = [
    ((1,2), (2,3), (-2,5), (-1,3)),
    ((1,2), (2,3), (-3,5), (-1,3)),
    ((1,2), (2,5), (-3,5), (-1,3)),
    ((1,2), (2,3), (-2,3), (-2,5)),
    ((2,3), (2,5), (-3,4), (-1,3)),
    ((2,3), (3,5), (-3,4), (-1,3)),
    ((1,2), (3,5), (-2,5), (-3,7)),
    ((2,3), (2,5), (-2,5), (-2,3)),
    ((3,4), (2,3), (-2,5), (-1,3)),
    ((2,3), (1,3), (-2,5), (-2,3)),
    ((1,2), (2,5), (-3,7), (-2,3)),
    ((1,2), (3,7), (-2,5), (-1,3)),
]
for a, b, c, e in mont_cases:
    L1 = (R(*a) + R(*b) + R(*c) + R(*e)).numerator_closure()
    L2 = (R(*a) + R(*c) + R(*b) + R(*e)).numerator_closure()
    res = analyze_pair(f"M({a},{b},{c},{e})", L1, L2, max_nc=24)
    if res and res[0] == 'ZERO':
        print(f"M({a},{b},{c},{e}): ZERO diff")

print("\n=== C. 5-strand Pretzel mutants P(p1,p2,p3,p4,p5) vs P(p1,p3,p2,p4,p5) ===")
p5_cases = [
    (3, 3, -3, -3, 3),
    (3, 3, -5, -3, 3),
    (3, 5, -3, -5, 3),
    (3, 3, -5, -5, 3),
    (3, 3, -3, -5, 5),
    (3, 5, -3, -5, -3),
    (3, -3, 5, -3, 3),
    (3, -3, 5, -5, 3),
    (3, -3, 5, -5, 5),
    (3, -3, 5, -3, -3),
    (3, 3, -5, 3, -5),
    (3, 3, -7, -3, 3),
    (3, -5, 5, -3, 3),
    (3, 3, -3, -3, 5),
    (3, 3, -3, -3, -3),
    (5, 3, -5, -3, 3),
]
for ps in p5_cases:
    p1, p2, p3, p4, p5 = ps
    L1 = (T(p1) + T(p2) + T(p3) + T(p4) + T(p5)).numerator_closure()
    L2 = (T(p1) + T(p3) + T(p2) + T(p4) + T(p5)).numerator_closure()
    res = analyze_pair(f"P5{ps}", L1, L2, max_nc=24)
    if res and res[0] == 'ZERO':
        print(f"P5{ps}: ZERO diff")

print("\n=== D. 2-tangle mutants with thick closures: (T1 + T2) vs (T1.rot(2) + T2) ===")
# Include T_{2,-3} and T_{3,-5} and T_{2,-3,2} etc.
t_list = [
    ("T(2,-3)", T(2) + T(-3)),
    ("T(3,-5)", T(3) + T(-5)),
    ("T(2,-5)", T(2) + T(-5)),
    ("T(3,-4)", T(3) + T(-4)),
    ("T(2,-3,-3)", T(2) + T(-3) + T(-3)),
    ("T(3,-3,3)", T(3) + T(-3) + T(3)),
    ("T(2,-3)*R(2,1)", (T(2) + T(-3)) * R(2, 1)),
    ("T(3,-5)*R(2,1)", (T(3) + T(-5)) * R(2, 1)),
    ("T(3,-3)*R(2,1)", (T(3) + T(-3)) * R(2, 1)),
    ("T(3,-3)*R(1,2)", (T(3) + T(-3)) * R(1, 2)),
    ("T(2,-3)*R(1,2)", (T(2) + T(-3)) * R(1, 2)),
    ("T(3,-5)*R(1,2)", (T(3) + T(-5)) * R(1, 2)),
    ("T(3,-5)*R(2,3)", (T(3) + T(-5)) * R(2, 3)),
    ("T(2,-3,2)", T(2) + T(-3) + T(2)),
    ("T(3,-3,-3)", T(3) + T(-3) + T(-3)),
]
for i in range(len(t_list)):
    for j in range(i, len(t_list)):
        n1, t1 = t_list[i]
        n2, t2 = t_list[j]
        for rot in [1, 2]:
            try:
                L1 = (t1 + t2).numerator_closure()
                L2 = (t1.rotate(2) + t2).numerator_closure() if rot == 2 else (t1.flip_horizontal() if hasattr(t1, 'flip_horizontal') else t1.rotate(2))
                if rot == 1:
                    continue
                if len(L1.link_components) != 1 or len(L2.link_components) != 1:
                    continue
                if len(L1.crossings) > 22:
                    continue
                res = analyze_pair(f"{n1}+{n2}", L1, L2, max_nc=22)
            except Exception as e:
                pass
