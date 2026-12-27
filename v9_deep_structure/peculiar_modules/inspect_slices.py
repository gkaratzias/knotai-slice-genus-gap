import snappy, sympy as sp
from spherogram.links.tangles import RationalTangle
t, d = sp.symbols('t d')
T = lambda n: RationalTangle(1, n)

def show(nm, L):
    L.simplify('basic')
    h = L.knot_floer_homology()
    by_d = {}
    for (a, m), v in h['ranks'].items():
        dd = int(m) - int(a)
        by_d[dd] = by_d.get(dd, 0) + int(v)*t**int(a)
    g = h['seifert_genus']; rk = h['total_rank']
    print(f'=== {nm} (g={g}, rk={rk}) ===')
    for dd in sorted(by_d):
        p = sp.expand(by_d[dd])
        print(f'  d={dd}: {p}   |  {sp.factor(p)}')

show('11n34 (Conway)', snappy.Manifold('11n34').link())
show('11n42 (KT)', snappy.Manifold('11n42').link())
show('P(4,3,-3,-3)', (T(4)+T(3)+T(-3)+T(-3)).numerator_closure())
show('P(4,-3,3,-3)', (T(4)+T(-3)+T(3)+T(-3)).numerator_closure())
show('P(2,3,-5,-3)', (T(2)+T(3)+T(-5)+T(-3)).numerator_closure())
show('P(2,-5,3,-3)', (T(2)+T(-5)+T(3)+T(-3)).numerator_closure())
show('13n3723', snappy.Manifold('13n3723').link())
show('13n3726', snappy.Manifold('13n3726').link())
show('K14n1681', snappy.Manifold('K14n1681').link())
show('K14n2096', snappy.Manifold('K14n2096').link())
show('K14n4056', snappy.Manifold('K14n4056').link())
show('K14n4179', snappy.Manifold('K14n4179').link())
