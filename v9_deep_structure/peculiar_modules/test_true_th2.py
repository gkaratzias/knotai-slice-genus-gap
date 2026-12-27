"""Build genuine THICKNESS >= 2 prime 4-strand Conway mutant knots!
1. Mutate T(2,-3) inside T(2,-3) + B3((1,2)^k) for k = 5, 6, 7, 8!
2. Mutate T(2,-3) inside a 3-braid or 4-braid with T(4,5)/T(3,7) core!
3. Also test `T(2,-3) + B3(w)` for longer positive braids (and negative T(2,-3) = T(-2,3)!)
   Remember: T(3,7) has d in (-6, -4) (negative d!), whereas T(2,-3) has d in (0, 1) —
   mixing positive crossings with a negative tangle can push thickness to 2 (or match signs: T(-2,3) + positive B3!).
4. Also test **P(p, q, r, s)** and **generalized pretzel / Montesinos** with T(2, -3) attached to a positive/negative thick tangle,
   specifically **2-strand satellite / cable** of 11n34 vs 11n42? Wait: a (2, 1)-cable of 11n34 is NOT a Conway mutant of (2,1)-cable of 11n42 (the Conway sphere intersects the cable in 8 points!).
   What IS a thickness >= 2 4-strand Conway mutant?
     - Take 11n34 (Conway) and 11n42 (KT), and **take a knot K_0 with th = 2 (e.g. T(3,7) = (s1 s2)^7) and put a Conway sphere around 4 strands**!
     - Wait: a **rational** replacement doesn't change HFK; replace a **trivial 2-strand twist** in T(3, 7) with **T(2, -3)** (Wait: in B3, T(2,-3) is glued to 2 strands of T(3,7) + 1 strand looped, OR take the **connected sum inside one tangle**? No, connected sum inside T2 just multiplies HFT(T2) by HFK(J), which gives K1#J vs K2#J!).
     - EVEN BETTER: **take `T(2, -3)` glued to `T(3, -4)`... wait: `T(3, -4)` as a 4-ended tangle = 3 vertical twists of 3, -4!** Wait, what about `T(2, -3)` glued to `T(2, -3) + T(2, -3)` (`P(2, -3, 2, -3, 2, -3)`)? No, let's check thickness of ALL of these!
"""
import sympy as sp
from spherogram import Link, Crossing
from spherogram.links.tangles import RationalTangle

t, d = sp.symbols('t d')

def hfk_info(L):
    L.simplify('basic')
    if len(L.link_components) != 1:
        return None
    h = L.knot_floer_homology()
    p = sp.Integer(0)
    ds = set()
    for (a, m), v in h['ranks'].items():
        dd = int(m) - int(a)
        ds.add(dd)
        p += int(v) * t**int(a) * d**dd
    return sp.expand(p), max(ds) - min(ds), (min(ds), max(ds)), h['seifert_genus'], h['total_rank'], len(L.crossings)

def report(label, i1, i2):
    p1, th1, dr1, g1, rk1, nc1 = i1
    p2, th2, dr2, g2, rk2, nc2 = i2
    if p1 == p2:
        print(f"  [ZERO] {label}: TH=({th1},{th2}) d={dr1} nc={nc1}")
        return False
    diff = sp.expand(p1 - p2)
    terms = sp.Add.make_args(diff)
    min_t = min(tm.as_coeff_exponent(t)[1] for tm in terms)
    min_d = min(tm.as_coeff_exponent(d)[1] for tm in terms)
    shifted = sp.expand(diff * t**(-min_t) * d**(-min_d))
    dt1 = sp.expand(shifted.subs(d, 1))
    pt = sp.Poly(dt1, t); m_tp1 = 0
    while pt.eval(-1) == 0:
        pt = pt.quo(sp.Poly(t + 1, t)); m_tp1 += 1
    pt2 = sp.Poly(dt1, t); m_tm1 = 0
    while pt2.eval(1) == 0:
        pt2 = pt2.quo(sp.Poly(t - 1, t)); m_tm1 += 1
    qd = sp.Poly(shifted, d)
    d_dep = (qd.eval(-1) != 0) or (d in sp.simplify(qd.quo(sp.Poly(d + 1, d)).as_expr()).free_symbols)
    flag = " *** COUNTEREXAMPLE! ***" if m_tp1 < 4 else ""
    print(f"  [NZ] {label}: nc={nc1} g3=({g1},{g2}) rk={rk1} TH=({th1},{th2}) d={dr1} d_dep={d_dep} m(-1)={m_tp1} m(1)={m_tm1}{flag}")
    print(f"       {sp.factor(shifted)}")
    if th1 >= 2 or d_dep:
        for deg_d, coef in qd.terms():
            ct = sp.Poly(coef, t); mc = 0
            while ct.eval(-1) == 0:
                ct = ct.quo(sp.Poly(t + 1, t)); mc += 1
            print(f"       d^{deg_d[0]} (m(-1)={mc}): {sp.factor(coef)}")
    return True

# 1. Check 6-strand Pretzel knots! Wait: P(3,-3,3,-3,3,2) etc.
T = lambda n: RationalTangle(1, n)
print("=== 1. Check 6-strand Pretzel mutants P(p1,p2,p3,p4,p5,p6) vs swapping (p2,p3) ===")
p6_list = [
    (2, 3, -5, -3, 3, -3),
    (2, 3, -5, -3, -3, 3),
    (2, 3, -5, 3, -3, -3),
    (2, 3, -3, 3, -3, -3),
    (2, 3, -3, -3, 3, -3),
    (2, 3, -3, -5, 3, -3),
    (2, 3, -5, 3, -5, -3),
    (2, 3, 3, -3, -3, -3),
]
for ps in p6_list:
    a,b,c,e,f,g = ps
    L1 = (T(a)+T(b)+T(c)+T(e)+T(f)+T(g)).numerator_closure()
    L2 = (T(a)+T(c)+T(b)+T(e)+T(f)+T(g)).numerator_closure()
    i1 = hfk_info(L1); i2 = hfk_info(L2)
    if i1 and i2:
        report(f"P6{ps}", i1, i2)

# 2. Check T(2,-3) + B3 with BOTH signs of T(2,-3), AND B3 = (1,2)^k for k=3..8, AND B4(1,2,3)^k!
def make_T1_plus_B3(p1, p2, braid_word, mutate=0):
    cs = []
    cur = [None, None, None]; bot = {}
    for g in braid_word:
        c = Crossing(); cs.append(c)
        i = abs(g) - 1
        lb, rb, rt, lt = (0, 1, 2, 3) if g > 0 else (1, 2, 3, 0)
        if cur[i] is None: bot[i] = (c, lb)
        else: cur[i][0][cur[i][1]] = c[lb]
        if cur[i+1] is None: bot[i+1] = (c, rb)
        else: cur[i+1][0][cur[i+1][1]] = c[rb]
        cur[i] = (c, lt); cur[i+1] = (c, rt)
    bot[2][0][bot[2][1]] = cur[2][0][cur[2][1]]
    t2_TL, t2_BL, t2_BR, t2_TR = cur[0], bot[0], bot[1], cur[1]
    def vtwist(n):
        tcs = []; b_l = b_r = c_l = c_r = None
        for k in range(abs(n)):
            c = Crossing(); tcs.append(c)
            lb, rb, rt, lt = (0, 1, 2, 3) if n > 0 else (1, 2, 3, 0)
            if k == 0: b_l, b_r = (c, lb), (c, rb)
            else:
                c_l[0][c_l[1]] = c[lb]; c_r[0][c_r[1]] = c[rb]
            c_l, c_r = (c, lt), (c, rt)
        return tcs, b_l, b_r, c_l, c_r
    cs1, l_bl, l_br, l_tl, l_tr = vtwist(p1)
    cs2, r_bl, r_br, r_tl, r_tr = vtwist(p2)
    cs.extend(cs1); cs.extend(cs2)
    l_tr[0][l_tr[1]] = r_tl[0][r_tl[1]]
    l_br[0][l_br[1]] = r_bl[0][r_bl[1]]
    t1_TL, t1_BL, t1_BR, t1_TR = l_tl, l_bl, r_br, r_tr
    if mutate == 1:
        t1_TL, t1_BL, t1_BR, t1_TR = t1_BR, t1_TR, t1_TL, t1_BL
    elif mutate == 2: # flip horizontal (R_y): swap TL<->TR, BL<->BR? Wait, need mirror? No, R_y flips crossings! Ignore for now.
        pass
    t1_TR[0][t1_TR[1]] = t2_TL[0][t2_TL[1]]
    t1_BR[0][t1_BR[1]] = t2_BL[0][t2_BL[1]]
    t1_TL[0][t1_TL[1]] = t2_TR[0][t2_TR[1]]
    t1_BL[0][t1_BL[1]] = t2_BR[0][t2_BR[1]]
    return Link(cs)

print("\n=== 2. Check T(p1,p2) + B3((1,2)^k) for k=4..7 and T(2,-3) / T(-2,3) / T(3,-5) ===")
for k in [4, 5, 6, 7]:
    w = [1, 2] * k
    for p1, p2 in [(2, -3), (-2, 3), (3, -5), (-3, 5)]:
        L1 = make_T1_plus_B3(p1, p2, w, 0)
        L2 = make_T1_plus_B3(p1, p2, w, 1)
        if len(L1.link_components) != 1: continue
        try:
            i1 = hfk_info(L1); i2 = hfk_info(L2)
            if i1 and i2:
                report(f"T({p1},{p2})+B3(12)^{k}", i1, i2)
        except Exception as e:
            print(f"  err k={k} ({p1},{p2}): {e}")

# 3. Put a T(2,-3) INSIDE the (1,2)^7 torus knot by connecting strands (0,1) at the top to bottom via T(2,-3)
#    AND twist (0,1) with (2) — actually let's test B3 word (1,2)^k + [1] and (1,2)^k + [2] and (1,1,2)^k!
print("\n=== 3. Check T(p1,p2) + B3((1,2)^k + [1]) and (1,1,2)^k ===")
for w in [[1,2]*4+[1], [1,2]*5+[1], [1,2]*6+[1], [1,1,2]*3, [1,1,2]*4, [1,2,2]*3, [1,2,2]*4, [1,2,1,2,1,2,1,1,2], [1,2,1,2,1,2,1,2,1]]:
    for p1, p2 in [(2, -3), (-2, 3), (3, -5), (-3, 5)]:
        L1 = make_T1_plus_B3(p1, p2, w, 0)
        L2 = make_T1_plus_B3(p1, p2, w, 1)
        if len(L1.link_components) != 1: continue
        try:
            if len(L1.crossings) > 21: continue
            i1 = hfk_info(L1); i2 = hfk_info(L2)
            if i1 and i2:
                report(f"T({p1},{p2})+B3{w}", i1, i2)
        except Exception as e:
            print(f"  err {w}: {e}")
