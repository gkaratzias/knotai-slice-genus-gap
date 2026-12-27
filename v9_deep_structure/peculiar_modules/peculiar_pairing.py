"""Exact bigraded peculiar-module builder & pairing for curves on S^2 \\ 4.

Follows Zibrowius (arXiv:1909.04267) Definitions 0.3, 1.3, 1.4, 1.10 and Theorem 1.11.
Squares in R^2:
  [0,1] x [0,1] is FRONT (orientation +1): 2=(0,0), 3=(1,0), 4=(1,1), 1=(0,1).
  Edges: a (x=0, 1-2), b (y=0, 2-3), c (x=1, 3-4), d (y=1, 4-1).
  Quiver (Fig 9):
    iota_1 = a, iota_2 = b, iota_3 = c, iota_4 = d.
    Around puncture 1 (between d and a): p_1: a -> d? Check Fig 9 / Def 1.18:
      p_i = iota_{i-1} p_i iota_i, q_i = iota_i q_i iota_{i-1} (with right module d(x) = y x a, so a is iota_y * a * iota_x).
      Let's use concrete direction labels:
        p_1 connects (d=4, a=1), p_2 connects (a=1, b=2), p_3 connects (b=2, c=3), p_4 connects (c=3, d=4).
        So CCW around front square (1 -> 2 -> 3 -> 4 -> 1) is:
          a -> b (p_2), b -> c (p_3), c -> d (p_4), d -> a (p_1).
        CW around front square (1 -> 4 -> 3 -> 2 -> 1) is:
          a -> d (q_1), d -> c (q_4), c -> b (q_3), b -> a (q_2).
        In both cases, going from site s1 to site s2 along a SINGLE elementary segment on FRONT or BACK:
          On FRONT face [0,1]x[0,1], the boundary is a square with edges a, b, c, d in CCW order:
            p-direction goes CCW around the boundary (keeping interior on LEFT).
            q-direction goes CW around the boundary (keeping interior on RIGHT).
          On BACK face, the orientation of S^2 reverses the cyclic order of (a,b,c,d):
            so a->d->c->b->a is p? Wait: p_1, p_2, p_3, p_4 ALWAYS go between the same adjacent edges:
            p_1: 1 (d <-> a), p_2: 2 (a <-> b), p_3: 3 (b <-> c), p_4: 4 (c <-> d).
            For a curve segment from site x to site y in FRONT:
              either CCW path (p's) or CW path (q's) — wait! In Def 1.10:
              "a(x->y) is the path whose orientation agrees with the orientations of p_i and q_i"!
              So on FRONT, moving along the curve gives a path around the boundary of the FRONT square,
              which is EITHER a product of p's (if going in p-direction: d->a->b->c->d) OR a product of q's (if going in q-direction: d->c->b->a->d)!
              Specifically, in Fig 9, ALL p's go CCW around the square (d -> a -> b -> c -> d), i.e.,
              p_1 goes d -> a (wait: arrow in quiver goes a -> d or d -> a? Either convention is isomorphic under p <-> q!).
              Let's fix:
                p_1: a -> d (actually arrow in partial: d(x)=y x p means x has idempotent iota_x = target, y has iota_y = source).
                On FRONT face (interior is front), p goes in order 1->2->3->4->1 (i.e. a -> b -> c -> d -> a: passing 2, 3, 4, 1),
                and q goes in order 4->3->2->1->4 (i.e. d -> c -> b -> a -> d: passing 4, 3, 2, 1).
                WAIT: p and q MUST go in OPPOSITE directions around EACH puncture (so p_i is on the front side of puncture i, q_i is on the back side — no! Each path a(x->y) passes around punctures, and a(y->x)*a(x->y) = p^4 or q^4!).
                Let's verify: for r(0/1), front segment connects a <-> c:
                  a -> b -> c passes (2, 3) => p_2 p_3!
                  c -> d -> a passes (4, 1) => p_4 p_1!
                  Composition: (p_4 p_1)(p_2 p_3) = p^4!
                Back segment connects c <-> a:
                  c -> b -> a passes (3, 2) => q_3 q_2!
                  a -> d -> c passes (1, 4) => q_1 q_4!
                  Composition: (q_1 q_4)(q_3 q_2) = q^4!
                CHECK! On FRONT, the curve segment x <-> y divides the front square into two sides:
                  - The side with p's has a(x->y) = p-letters on one side, a(y->x) = p-letters on the other!
                  - On BACK, the curve segment divides the back square into two sides:
                  - a(x->y) = q-letters on one side, a(y->x) = q-letters on the other!
                CHECK THAT! In r(0/1):
                  x in a, y in c.
                  Front: d(x) += y * (p_3 p_2) [bottom, passes 2,3], d(y) += x * (p_1 p_4) [top, passes 4,1].
                  Back:  d(x) += y * (q_4 q_1) [top, passes 1,4], d(y) += x * (q_2 q_3) [bottom, passes 3,2].
                  Wait: in d(d(x)):
                    p-term: x * (p_1 p_4)(p_3 p_2) -> wait reverse order: p_1 p_4 p_3 p_2 = p^4? Let's write algebra path in order of traversal:
                    x->y (front): p_2 p_3, then y->x (front): p_4 p_1 => p_2 p_3 p_4 p_1 = p^4!
                    x->y (back):  q_1 q_4, then y->x (back):  q_3 q_2 => q_1 q_4 q_3 q_2 = q^4!
                    Cross terms: (front then back) passes p_2 p_3 q_3 q_2 = 0 because p_3 q_3 = 0!
                                 (back then front) passes q_1 q_4 p_4 p_1 = 0 because q_4 p_4 = 0!
                  OH!! THAT IS 100.00% EXACT!!
                  Every front segment gives p-labels (leaving interior on its RIGHT or LEFT consistently, wait: around the FRONT square, moving CW on one side and CW on the other side: a->b->c is CCW, c->d->a is CCW! So traversing the FRONT square boundary CCW = p, and traversing the BACK square boundary CW = q!)
"""
from collections import defaultdict
import sympy as sp

SITES = ['a', 'b', 'c', 'd']  # 0=a(1-2), 1=b(2-3), 2=c(3-4), 3=d(4-1)
# Punctures: 1 between d(3) and a(0), 2 between a(0) and b(1), 3 between b(1) and c(2), 4 between c(2) and d(3).
# p-direction (CCW on front square): 0->1 (p2), 1->2 (p3), 2->3 (p4), 3->0 (p1)
# q-direction (CW on front square):  0->3 (q1), 3->2 (q4), 2->1 (q3), 1->0 (q2)

def p_path(s1, s2):
    """Letters in p-direction from site s1 to site s2 (tuples ('p', puncture))."""
    out = []
    cur = s1
    while cur != s2:
        nxt = (cur + 1) % 4
        punc = {0: 2, 1: 3, 2: 4, 3: 1}[cur]
        out.append(('p', punc))
        cur = nxt
    return tuple(out)

def q_path(s1, s2):
    """Letters in q-direction from site s1 to site s2 (tuples ('q', puncture))."""
    out = []
    cur = s1
    while cur != s2:
        nxt = (cur - 1) % 4
        punc = {0: 1, 3: 4, 2: 3, 1: 2}[cur]
        out.append(('q', punc))
        cur = nxt
    return tuple(out)

def build_module_from_segments(n_gens, gen_sites, segments):
    """segments: list of (u, v, face) where face in {'F', 'B'}.
    On face 'F', edge connects gen u (site su) and gen v (site sv) using p-paths.
    On face 'B', edge connects gen u and gen v using q-paths.
    Check d^2 = p^4 + q^4!
    """
    adj = defaultdict(list)
    for u, v, face in segments:
        su, sv = gen_sites[u], gen_sites[v]
        assert su != sv, f"same site {su} for {u}-{v}"
        if face == 'F':
            l_uv = p_path(su, sv)
            l_vu = p_path(sv, su)
        else:
            l_uv = q_path(su, sv)
            l_vu = q_path(sv, su)
        adj[u].append((v, l_uv))
        adj[v].append((u, l_vu))
    # Verify d^2 = p^4 + q^4
    def mul(a, b):
        # if a[-1] and b[0] are p_i, q_i or q_i, p_i => 0
        if a and b and a[-1][1] == b[0][1] and a[-1][0] != b[0][0]:
            return None
        return a + b
    for u in range(n_gens):
        terms = defaultdict(int)
        for v, l1 in adj[u]:
            for w, l2 in adj[v]:
                m = mul(l1, l2)
                if m is not None:
                    terms[(w, m)] = (terms[(w, m)] + 1) % 2
        nonzero = [(w, m) for (w, m), c in terms.items() if c == 1]
        assert len(nonzero) == 2 and all(w == u for w, _ in nonzero), f"d^2 failed at {u}: {nonzero}"
        kinds = sorted([m[0][0] for _, m in nonzero])
        assert kinds == ['p', 'q'] and all(len(m) == 4 for _, m in nonzero), f"curvature bad at {u}: {nonzero}"
    return adj

def compute_gradings(n_gens, gen_sites, adj, signs):
    """signs: dict puncture 1..4 -> +1 (in) or -1 (out), sum=0.
    d increases delta by 1, preserves Abar.
    delta(p_i) = delta(q_i) = 1/2. Abar(p_i) = Abar(q_i) = signs[i].
    So for u -> v with label L:
      delta(v) = delta(u) + 1 - len(L)/2
      Abar(v)  = Abar(u)  - sum(signs[i] for _, i in L)
    """
    delta = {0: sp.Rational(0)}
    abar = {0: 0}
    stack = [0]
    while stack:
        u = stack.pop()
        for v, L in adj[u]:
            dv = delta[u] + 1 - sp.Rational(len(L), 2)
            av = abar[u] - sum(signs[i] for _, i in L)
            if v in delta:
                assert delta[v] == dv, f"delta mismatch at {v}: {delta[v]} vs {dv}"
                assert abar[v] == av, f"abar mismatch at {v}: {abar[v]} vs {av}"
            else:
                delta[v] = dv
                abar[v] = av
                stack.append(v)
    return delta, abar

def build_irrat_0_1(n, pair):
    """Build i_n(0/1; pair) where pair is (4,1) or (2,3).
    Trace the curve in R^2 \\ Z^2!
    Line y = 1 (pair (4,1)): row alternates 1=(0,1), 4=(1,1), 1=(2,1), 4=(3,1), ...
    Square [k, k+1] x [j, j+1] has face 'F' if (k+j)%2==0 else 'B'.
    Let's trace a pushoff of y = 1 with period 4n along x:
      Cross y=1 UP at x=0.5 (site d).
      Stay at y=1+eps for x in (0.5, 2n+0.5): crosses x=1, 2, ..., 2n (which alternate c and a!).
      Cross y=1 DOWN at x=2n+0.5 (site d).
      Stay at y=1-eps for x in (2n+0.5, 4n+0.5): crosses x=2n+1, ..., 4n (alternate c and a!).
    """
    def edge_site(x_int, y_int):
        # vertical edge at x=x_int, between y=y_int and y=y_int+1
        # x even -> 'a' (0), x odd -> 'c' (2)
        return 0 if x_int % 2 == 0 else 2
    def horiz_site(y_int):
        return 3 if y_int % 2 == 1 else 1 # y odd -> 'd' (3), y even -> 'b' (1)
    y0 = 1 if set(pair) == {4, 1} else 0
    # sequence of (site, face_after) around the loop
    # Start at x=0.5, y=y0 going from y0-eps to y0+eps
    sites = []
    faces = []
    # Crossing 1: horiz edge y0 at x=0.5, moving into square [0,1] x [y0, y0+1]
    sites.append(horiz_site(y0))
    for k in range(1, 2*n + 1):
        # face of square [k-1, k] x [y0, y0+1]
        faces.append('F' if (k - 1 + y0) % 2 == 0 else 'B')
        sites.append(edge_site(k, y0))
    # face from x=2n to x=2n+0.5 in [2n, 2n+1] x [y0, y0+1]
    faces.append('F' if (2*n + y0) % 2 == 0 else 'B')
    # Crossing 2: horiz edge y0 at x=2n+0.5, moving into [2n, 2n+1] x [y0-1, y0]
    sites.append(horiz_site(y0))
    for k in range(2*n + 1, 4*n + 1):
        faces.append('F' if (k - 1 + y0 - 1) % 2 == 0 else 'B')
        sites.append(edge_site(k, y0 - 1))
    faces.append('F' if (4*n + y0 - 1) % 2 == 0 else 'B')
    N = len(sites)
    assert N == 4*n + 2
    segs = [(i, (i+1) % N, faces[i]) for i in range(N)]
    return N, sites, segs

# Check! Note that p_path/q_path for a curve in R^2 has alternating face orientation,
# wait: in a checkerboard [k, k+1]x[j, j+1], we checked d^2 = p^4 + q^4 holds automatically!
# Test matching s1=+1, s4=-1, s2=+1, s3=-1 (1->4, 2->3) and s1=+1, s2=-1, s3=+1, s4=-1 (1->2, 3->4)
for name, signs in [("1->4, 2->3", {1:1, 4:-1, 2:1, 3:-1}), ("1->2, 3->4", {1:1, 2:-1, 3:1, 4:-1}), ("1->3, 2->4", {1:1, 3:-1, 2:1, 4:-1})]:
    print(f"=== Matching {name} ===")
    for n in [1, 2]:
        for pair in [(4,1), (2,3)]:
            N, sites, segs = build_irrat_0_1(n, pair)
            adj = build_module_from_segments(N, sites, segs)
            try:
                delta, abar = compute_gradings(N, sites, adj, signs)
                # Poincare poly of generators
                d, t = sp.symbols('d t')
                P = sum(d**delta[i] * t**abar[i] for i in range(N))
                print(f"  i_{n}(0/1; {pair}): N={N}, gen_poly = {sp.expand(P)}")
            except AssertionError as e:
                print(f"  i_{n}(0/1; {pair}): NOT GRADABLE ({e})")
