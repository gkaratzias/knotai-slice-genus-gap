"""Compute EXACT bigraded HF(i_1(0/1; 4,1), i_1(2/1; 1,4)) vs HF(i_1(0/1; 4,1), i_1(2/1; 2,3))!
Recall line of slope 2/1:
  (x, y) -> (x + 1, y + 2) is the lattice vector (q=1, p=2).
  Line y = 2x + 1 passes through (0,1)=1, (1,3)~(1,1)=4! -> pair (1, 4)!
  Line y = 2x     passes through (0,0)=2, (1,2)~(1,0)=3! -> pair (2, 3)!
Push-off with n=1 (2n=2 intervals per side, period 4 intervals = delta_x = 4, delta_y = 8):
  Cross line UP-LEFT (from below-right to above-left) at s = 0.25 (inside [0,1] x [y0, y0+2])
  Wait: even simpler, write a GENERAL exact builder build_irrat(p, q, n, x0, y0)
  for ANY slope p/q and ANY n >= 1, by walking along a piecewise-linear push-off of
  (x(s), y(s)) = (x0 + q*s, y0 + p*s) + eps(s) * (-p, q)!
  where eps(s) = +eps for s in (0.5, 2n+0.5) and eps(s) = -eps for s in (2n+0.5, 4n+0.5)!
"""
from fractions import Fraction
import sympy as sp
from peculiar_pairing import build_module_from_segments, compute_gradings, build_irrat_0_1
from compute_mor import make_mod, compute_hf

def build_irrat(p, q, n, x0, y0):
    """Exact curve i_n(p/q; pair through (x0,y0) and (x0+q, y0+p)).
    Walk s in [0, 4n), with eps = +tiny on (0.5, 2n+0.5) and eps = -tiny on (2n+0.5, 4n+0.5).
    At s = k (integer 1..4n), curve passes close to lattice point (x0 + k*q, y0 + k*p) on the side sign(eps)*(-p, q)!
    Between s = k and s = k+1, if k == 0 (i.e. s=0.5) or k == 2n (i.e. s=2n+0.5), it crosses the line!
    Collect all crossings of vertical lines x=int and horizontal lines y=int in exact order using tiny eps!
    """
    eps = Fraction(1, 1000)
    # Piecewise linear vertices (x, y) in R^2:
    # Start at s=0.5 on the line: (x0 + 0.5*q, y0 + 0.5*p)
    # Go straight to (x0 + 0.5*q - eps*p, y0 + 0.5*p + eps*q)
    # Go straight to (x0 + (2n+0.5)*q - eps*p, y0 + (2n+0.5)*p + eps*q)
    # Cross line to (x0 + (2n+0.5)*q + eps*p, y0 + (2n+0.5)*p - eps*q)
    # Go straight to (x0 + (4n+0.5)*q + eps*p, y0 + (4n+0.5)*p - eps*q)
    # Cross back to start (modulo (4n*q, 4n*p) which is in (2Z)^2!)
    def pt(s, side):
        return (Fraction(x0) + s * q - side * eps * p, Fraction(y0) + s * p + side * eps * q)
    verts = [
        pt(Fraction(1, 2), +1),
        pt(Fraction(2*n) + Fraction(1, 2), +1),
        pt(Fraction(2*n) + Fraction(1, 2), -1),
        pt(Fraction(4*n) + Fraction(1, 2), -1),
    ]
    def V(x): return 0 if x % 2 == 0 else 2
    def H(y): return 3 if y % 2 == 1 else 1
    def F(x, y): return 'F' if (x + y) % 2 == 0 else 'B'
    crossings = []  # (seg_idx, t_param, site, face_after)
    M = len(verts)
    for idx in range(M):
        ax, ay = verts[idx]
        bx, by = verts[(idx + 1) % M]
        if idx == M - 1:
            bx += 4 * n * q
            by += 4 * n * p
        dx, dy = bx - ax, by - ay
        evs = []
        if dx != 0:
            x_lo, x_hi = (ax, bx) if dx > 0 else (bx, ax)
            for xi in range(int(x_lo // 1) - 1, int(x_hi // 1) + 2):
                tp = (Fraction(xi) - ax) / dx
                if 0 < tp < 1:
                    yv = ay + tp * dy
                    assert yv.denominator != 1, f"hit lattice ({xi}, {yv})"
                    evs.append((tp, 'V', xi, int(yv // 1)))
        if dy != 0:
            y_lo, y_hi = (ay, by) if dy > 0 else (by, ay)
            for yi in range(int(y_lo // 1) - 1, int(y_hi // 1) + 2):
                tp = (Fraction(yi) - ay) / dy
                if 0 < tp < 1:
                    xv = ax + tp * dx
                    assert xv.denominator != 1, f"hit lattice ({xv}, {yi})"
                    evs.append((tp, 'H', int(xv // 1), yi))
        evs.sort(key=lambda z: z[0])
        for tp, kind, xi, yi in evs:
            # midpoint just AFTER crossing
            te = tp + Fraction(1, 1000000)
            xm, ym = ax + te * dx, ay + te * dy
            face_after = F(int(xm // 1), int(ym // 1))
            site = V(xi) if kind == 'V' else H(yi)
            crossings.append((site, face_after))
    # Reduce any backtracking bigons (consecutive identical sites)
    changed = True
    while changed:
        changed = False
        n_c = len(crossings)
        for i in range(n_c):
            j = (i + 1) % n_c
            if crossings[i][0] == crossings[j][0]:
                # remove both i and j (i.e. pull curve tight across edge)
                if i < j:
                    crossings = crossings[:i] + crossings[i+1:j] + crossings[j+1:]
                else:
                    crossings = crossings[1:-1]
                changed = True
                break
    N = len(crossings)
    sites = [c[0] for c in crossings]
    segs = [(i, (i + 1) % N, crossings[i][1]) for i in range(N)]
    return N, sites, segs

# Test matching 1->4, 2->3 (s={1:1, 4:-1, 2:1, 3:-1}) admits BOTH 0/1 and 2/1!
sg_h = {1: 1, 4: -1, 2: 1, 3: -1}
i1_01_41 = make_mod(build_irrat(0, 1, 1, 0, 1), sg_h)
i1_01_23 = make_mod(build_irrat(0, 1, 1, 0, 0), sg_h)
i1_21_14 = make_mod(build_irrat(2, 1, 1, 0, 1), sg_h)
i1_21_23 = make_mod(build_irrat(2, 1, 1, 0, 0), sg_h)
print("i1(0/1; 4,1) N=", i1_01_41[0], "i1(2/1; 1,4) N=", i1_21_14[0], "i1(2/1; 2,3) N=", i1_21_23[0])

for L in [10, 14]:
    print(f"--- L={L} ---")
    p_same = compute_hf(i1_01_41, i1_21_14, sg_h, max_delta_len=L)
    p_opp  = compute_hf(i1_01_41, i1_21_23, sg_h, max_delta_len=L)
    print("  HF(i1(0/1;4,1), i1(2/1;1,4)) =", p_same)
    print("  HF(i1(0/1;4,1), i1(2/1;2,3)) =", p_opp)
    print("  DIFF (same - opp)            =", sp.expand(p_same - p_opp))

# ALSO test i2(0/1; 4,1) vs i1(2/1; 1,4) and i1(2/1; 2,3) AND i1(0/1; 4,1) vs i1(2/3; 1,4) and i1(2/3; 2,3)!
i1_23_14 = make_mod(build_irrat(2, 3, 1, 0, 1), sg_h)
i1_23_23 = make_mod(build_irrat(2, 3, 1, 0, 0), sg_h)
print("\n--- slope 0/1 vs slope 2/3 (L=12) ---")
p_s = compute_hf(i1_01_41, i1_23_14, sg_h, max_delta_len=12)
p_o = compute_hf(i1_01_41, i1_23_23, sg_h, max_delta_len=12)
print("  HF(i1(0/1;4,1), i1(2/3;1,4)) =", p_s)
print("  HF(i1(0/1;4,1), i1(2/3;2,3)) =", p_o)
print("  DIFF (same - opp)            =", sp.expand(p_s - p_o))

# ALSO test i1(0/1; 4,1) vs i1(0/1; 4,1) WITH i1 -> i2, i3!
i2_01_41 = make_mod(build_irrat(0, 1, 2, 0, 1), sg_h)
i2_01_23 = make_mod(build_irrat(0, 1, 2, 0, 0), sg_h)
print("\n--- slope 0/1 vs slope 0/1, n=1,2 (L=12) ---")
for nm, a, b in [("i1,i1 same", i1_01_41, i1_01_41), ("i1,i2 same", i1_01_41, i2_01_41), ("i2,i2 same", i2_01_41, i2_01_41), ("i2,i2 opp", i2_01_41, i2_01_23)]:
    print(f"  HF({nm}) =", compute_hf(a, b, sg_h, max_delta_len=12))
