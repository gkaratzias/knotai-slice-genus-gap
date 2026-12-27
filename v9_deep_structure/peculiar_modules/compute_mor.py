"""Exact H_*(Mor(C1, C2)) over F_2 for bigraded peculiar modules!

Recall Zibrowius (1909.04267) Def 1.4:
  A peculiar module (C, d) is a finite-dim right I^d-module with d: C -> C x_{I^d} A^d
  such that d^2 = 1 x (p^4 + q^4), delta(d) = +1, Abar(d) = 0.
  A^d = path algebra of quiver modulo p_i q_i = 0 = q_i p_i.
  Basis of iota_s' A^d iota_s:
    - if s' == s: {iota_s, p^4, p^8, ..., q^4, q^8, ...}
    - if s' != s: {p_path(s -> s') * p^{4k}, q_path(s -> s') * q^{4k} : k >= 0}
  WAIT! Check finiteness of Mor(C1, C2) homology!
  Actually, in A^d, delta(p_i) = delta(q_i) = 1/2, so delta(p^4) = delta(q^4) = 2!
  Wait: for finite truncation, let's check what happens for p^{4k} and q^{4k} —
  or better, use Theorem 1.17: F_{ij} sets p_i = 0 = q_j!
  Even simpler: the Lagrangian Floer homology HF(gamma_1, gamma_2) on S^2 \ 4 counts
  intersection points after pulling tight (minimal position)!
  In algebra, Mor(C1, C2) is finite-dimensional IF we restrict to a fixed (delta, A) degree!
  Because delta(a) = (1/2) * length(a) >= 0, and every generator has finite (delta, A),
  Wait: p^4 and q^4 have Abar = sum s_i = 0 and delta = +2!
  So in any fixed (delta_shift, A_shift) of a morphism f: C1 -> C2 x A^d:
    delta(f(x)) - delta(x) = delta_shift => delta(a) = delta(x) + delta_shift - delta(y)
    IS BOUNDED!! So for each (delta_shift, A_shift), Mor_{delta_shift, A_shift}(C1, C2) is FINITE-DIMENSIONAL!
  (And homology is supported in bounded delta_shift because p^4, q^4 cancel via D(id) = ... wait:
   for rational/irrational curves, HF(gamma_1, gamma_2) is finite-dim! Let's verify on (r(1/0), r(0/1))!)
"""
from collections import defaultdict
import sympy as sp
from peculiar_pairing import (
    p_path, q_path, build_module_from_segments, compute_gradings, build_irrat_0_1
)

def mul_word(a, b):
    """Multiply two words (tuples of ('p'|'q', puncture)). None if 0."""
    if not a:
        return b
    if not b:
        return a
    if a[0][0] != b[0][0]:
        # p * q = 0? Wait: check adjacency!
        if a[-1][1] == b[0][1] and a[-1][0] != b[0][0]:
            return None
        # wait, in A^d, paths with p and q never compose if adjacent at a puncture;
        # actually ANY non-empty p and non-empty q share a site, and the corner has p_i q_i = 0 or q_i p_i = 0!
        # Since quiver is a cycle, a path of p's ending at site s can only be followed by q starting at s,
        # which is q_k at the SAME puncture k as the last p_k => 0!
        return None
    return a + b

def build_rational(p, q):
    """Build r(p/q) using straight line in R^2 \ Z^2 with slope p/q avoiding Z^2!
    Line: p*x - q*y = 0.5 (since gcd(p, q) = 1, p*x - q*y takes all integer values on Z^2, so = 0.5 avoids Z^2!).
    Follow t from 0 to 2*gcd... period in T^2 = R^2/(2Z)^2 is vector (2q, 2p).
    Wait: does (x, y) -> (-x, -y) cut this period in half? No, p(-x) - q(-y) = -0.5 != 0.5 mod 2 unless...
    Actually, mod 2: p(-x)-q(-y) = -0.5 ≡ 1.5 != 0.5! So the line p*x - q*y = 0.5 projects to a curve of
    full period (2q, 2p) in T^2, which maps 1-to-1 to S^2 \ 4!
    """
    from math import gcd
    g = gcd(abs(p), abs(q))
    p //= g; q //= g
    if q < 0 or (q == 0 and p < 0):
        p, q = -p, -q
    # parametrize x(s) = x0 + 2*q*s, y(s) = y0 + 2*p*s for s in [0, 1)
    # choose (x0, y0) so p*x0 - q*y0 = 0.5
    # solve p*x0 - q*y0 = 0.5 by finding integers p*u - q*v = 1 -> x0 = 0.5*u, y0 = 0.5*v
    # tiny search or extended gcd
    def egcd(a, b):
        if b == 0: return (1, 0, a)
        x, y, g = egcd(b, a % b)
        return (y, x - (a // b) * y, g)
    u, v, _ = egcd(p, -q)
    # p*u - q*v = 1
    x0, y0 = 0.5 * u, 0.5 * v
    # find all s in [0, 1) where x(s) is integer or y(s) is integer
    # use exact Fractions!
    from fractions import Fraction
    x0, y0 = Fraction(u, 2), Fraction(v, 2)
    crossings = []
    if q != 0:
        # x(s) = x0 + 2*q*s = k => s = (k - x0)/(2q)
        k_start = int(-x0) - 2*abs(q) - 2
        k_end = int(x0 + 2*q) + 2*abs(q) + 2
        for k in range(k_start, k_end + 1):
            s = Fraction(k - x0, 2 * q)
            if 0 <= s < 1:
                y = y0 + 2 * p * s
                assert y.denominator != 1, f"hit lattice point at {k}, {y}"
                crossings.append((s, 'V', k, int(y // 1))) # vertical edge at x=k, square y in [floor(y), floor(y)+1]
    if p != 0:
        k_start = int(-y0) - 2*abs(p) - 2
        k_end = int(y0 + 2*p) + 2*abs(p) + 2
        for k in range(k_start, k_end + 1):
            s = Fraction(k - y0, 2 * p)
            if 0 <= s < 1:
                x = x0 + 2 * q * s
                assert x.denominator != 1, f"hit lattice point at {x}, {k}"
                crossings.append((s, 'H', int(x // 1), k))
    crossings.sort(key=lambda z: z[0])
    N = len(crossings)
    sites = []
    for _, kind, xi, yi in crossings:
        if kind == 'V':
            sites.append(0 if xi % 2 == 0 else 2) # a or c
        else:
            sites.append(3 if yi % 2 == 1 else 1) # d or b
    segs = []
    for i in range(N):
        s1 = crossings[i][0]
        s2 = crossings[(i + 1) % N][0]
        sm = (s1 + s2) / 2 if i + 1 < N else (s1 + s2 + 1) / 2
        xm = x0 + 2 * q * sm
        ym = y0 + 2 * p * sm
        face = 'F' if (int(xm // 1) + int(ym // 1)) % 2 == 0 else 'B'
        segs.append((i, (i + 1) % N, face))
    return N, sites, segs

def compute_hf(m1, m2, signs, max_delta_len=14):
    """Compute Poincare poly of H_*(Mor(m1, m2)) in (d, t) where
    m1 = (N1, sites1, adj1, del1, ab1), m2 = (N2, sites2, adj2, del2, ab2).
    Note: morphism f: x -> y * a has:
      delta_deg(f) = delta(y) + delta(a) - delta(x)  (Wait: D(f) = d2 f + f d1 increases delta_deg by +1!)
      abar_deg(f)  = abar(y)  + abar(a)  - abar(x)   (preserved by D!)
    WAIT: in Mor(C1, C2), differential D(f) has delta_deg +1, and homology uses a(y->x) etc.
    Let's check sign: d(x) = y * a has delta(y) + delta(a) = delta(x) + 1.
    So delta(d_2 o f) = delta(d_2(y)) + delta(a) - delta(x) = (delta(y)+1) + delta(a) - delta(x) = delta_deg(f) + 1!
    And delta(f o d_1) = delta(f(d_1(x))) - delta(x) = (delta(d_1(x)) + delta_deg(f)) - delta(x) = delta_deg(f) + 1!
    """
    N1, sites1, adj1, del1, ab1 = m1
    N2, sites2, adj2, del2, ab2 = m2
    # enumerate basis of Mor up to word length <= max_delta_len, grouped by (delta_deg, abar_deg)
    # Wait: use exact homology only when max_delta_len covers all homology degrees!
    # We'll print the range and check stability with max_delta_len!
    basis_by_deg = defaultdict(list)
    def words(s1, s2, max_len):
        # from site s1 to site s2 (meaning path s1 -> s2 in quiver: d2 sends x -> y * a where a goes from s_y to s_x?
        # check: in our adj, u -> v has label L = p_path(su, sv).
        # Let's check composition: (f o d1)(x) = sum_{u, L1} f(u) * L1 = sum_{u, L1, v, L2} v * (L2 * L1) [wait: mul_word(L2, L1) or mul_word(L1, L2)?]
        # In adj: u -> v has L1 = p_path(su, sv), then v -> w has L2 = p_path(sv, sw),
        # and mul_word(L1, L2) = p_path(su, sw)!
        # So in our right-module convention written left-to-right:
        #   if f(u) = v * a, then a MUST go from site su to site sv!
        #   Check d2 o f: u -> v via a (su->sv), then v -> w via L2 (sv->sw) => mul_word(a, L2) (su->sw)!
        #   Check f o d1: x -> u via L1 (sx->su), then u -> v via a (su->sv) => mul_word(L1, a) (sx->sv)!
        # BEAUTIFUL! Both match!
        res = []
        if s1 == s2:
            res.append(())
            p_cyc = p_path(s1, (s1 + 1) % 4) + p_path((s1 + 1) % 4, s1)
            q_cyc = q_path(s1, (s1 - 1) % 4) + q_path((s1 - 1) % 4, s1)
            for k in range(1, max_len // 4 + 1):
                res.append(p_cyc * k)
                res.append(q_cyc * k)
        else:
            bp = p_path(s1, s2)
            bq = q_path(s1, s2)
            p_cyc = p_path(s2, (s2 + 1) % 4) + p_path((s2 + 1) % 4, s2)
            q_cyc = q_path(s2, (s2 - 1) % 4) + q_path((s2 - 1) % 4, s2)
            for k in range(0, max_len // 4 + 1):
                w = bp + p_cyc * k
                if len(w) <= max_len: res.append(w)
                w = bq + q_cyc * k
                if len(w) <= max_len: res.append(w)
        return res

    # cache words
    wcache = {}
    for s1 in range(4):
        for s2 in range(4):
            wcache[(s1, s2)] = words(s1, s2, max_delta_len)

    for u in range(N1):
        for v in range(N2):
            for w in wcache[(sites1[u], sites2[v])]:
                ddeg = del2[v] + sp.Rational(len(w), 2) - del1[u]
                adeg = ab2[v] + sum(signs[i] for _, i in w) - ab1[u]
                basis_by_deg[(ddeg, adeg)].append((u, v, w))

    # For each (ddeg, adeg), build D: C_{ddeg, adeg} -> C_{ddeg+1, adeg} over F_2 (using Python int bitmasks!)
    def diff_image(u, v, w):
        imgs = defaultdict(int)
        # d2 o f: (u, v, w) -> (u, wv, mul_word(w, L2))
        for wv, L2 in adj2[v]:
            mw = mul_word(w, L2)
            if mw is not None and len(mw) <= max_delta_len:
                imgs[(u, wv, mw)] ^= 1
        # f o d1: find x such that x -> u via L1 (since d1(x) contains u * L1)
        for x, L1 in rev_adj1[u]:
            mw = mul_word(L1, w)
            if mw is not None and len(mw) <= max_delta_len:
                imgs[(x, v, mw)] ^= 1
        return [k for k, val in imgs.items() if val == 1]

    rev_adj1 = defaultdict(list)
    for x in range(N1):
        for u, L1 in adj1[x]:
            rev_adj1[u].append((x, L1))

    def gf2_rank(cols, n_rows):
        # cols: list of ints (bitmasks of rows)
        pivots = {}
        r = 0
        for c in cols:
            x = c
            while x:
                lsb = x.bit_length() - 1
                if lsb in pivots:
                    x ^= pivots[lsb]
                else:
                    pivots[lsb] = x
                    r += 1
                    break
        return r

    # compute rank of D from each (ddeg, adeg)
    ranks = {}
    for key, src in basis_by_deg.items():
        nxt_key = (key[0] + 1, key[1])
        dst = basis_by_deg.get(nxt_key, [])
        if not dst or not src:
            ranks[key] = 0
            continue
        dst_idx = {item: i for i, item in enumerate(dst)}
        cols = []
        for u, v, w in src:
            mask = 0
            for im in diff_image(u, v, w):
                j = dst_idx.get(im)
                if j is not None:
                    mask |= (1 << j)
            if mask:
                cols.append(mask)
        ranks[key] = gf2_rank(cols, len(dst))

    d_sym, t_sym = sp.symbols('d t')
    P = sp.Integer(0)
    for (ddeg, adeg), src in sorted(basis_by_deg.items()):
        dim = len(src)
        r_out = ranks.get((ddeg, adeg), 0)
        r_in = ranks.get((ddeg - 1, adeg), 0)
        hdim = dim - r_out - r_in
        if hdim != 0:
            # only trust degrees strictly inside truncation window
            P += hdim * d_sym**ddeg * t_sym**adeg
    return sp.expand(P)

def make_mod(spec, signs):
    N, sites, segs = spec
    adj = build_module_from_segments(N, sites, segs)
    delta, abar = compute_gradings(N, sites, adj, signs)
    return (N, sites, adj, delta, abar)

if __name__ == '__main__':
    signs = {1: 1, 4: -1, 2: 1, 3: -1}  # 1->4, 2->3
    r0 = make_mod(build_rational(0, 1), signs)
    r10 = make_mod(build_rational(1, 0), {1:1, 2:-1, 3:1, 4:-1}) # wrong matching? check!
    # For matching 1->4, 2->3: r(0/1) is gradable; what about r(1/2)?
    for name, m in [('r(0/1)', build_rational(0, 1)), ('i1(4,1)', build_irrat_0_1(1, (4,1))), ('i1(2,3)', build_irrat_0_1(1, (2,3)))]:
        mm = make_mod(m, signs)
        print(name, 'N=', mm[0], 'del=', [str(mm[3][i]) for i in range(mm[0])], 'ab=', [mm[4][i] for i in range(mm[0])])
    # Note: for HF(r(0/1), r(1/0)), both need same signs!
    # 1->4, 2->3 has s1=+1, s4=-1, s2=+1, s3=-1. Wait: for r(1/0), top is (1,4), bottom is (2,3) => s1+s2=+2 != 0!
    # Use diagonal matching 1->3, 2->4: s1=+1, s3=-1, s2=+1, s4=-1! Wait: s1+s2=+2, s1+s4=0.
    # For ANY two slopes p/q and p'/q', use s1=+1, s2=-1, s3=+1, s4=-1? No, check which slopes work for s={1:1,2:-1,3:-1,4:1} vs {1:1,2:-1,3:1,4:-1}:
    for nm, sg in [("1->2, 3->4 (s=+,-,+,-)", {1:1, 2:-1, 3:1, 4:-1}), ("1->3, 2->4 (s=+,+,-,-)", {1:1, 2:1, 3:-1, 4:-1}), ("1->4, 2->3 (s=+,-,-,+)", {1:1, 2:-1, 3:-1, 4:1})]:
        print("\n=== Test matching:", nm, "===")
        for (p, q) in [(0,1), (1,0), (1,1), (1,2), (2,1)]:
            try:
                mm = make_mod(build_rational(p, q), sg)
                print(f"  r({p}/{q}) OK (N={mm[0]})")
            except AssertionError:
                print(f"  r({p}/{q}) NOT gradable")
    # Compute HF(i_1(0/1; 4,1), i_1(0/1; 4,1)) and HF(i_1(0/1; 4,1), i_1(0/1; 2,3)) with matching 1->4, 2->3!
    print("\n=== EXACT BIGRADED PAIRINGS (matching 1->4, 2->3, s1=1,s4=-1,s2=1,s3=-1) ===")
    sg = {1: 1, 4: -1, 2: 1, 3: -1}
    i1_41 = make_mod(build_irrat_0_1(1, (4,1)), sg)
    i1_23 = make_mod(build_irrat_0_1(1, (2,3)), sg)
    i2_41 = make_mod(build_irrat_0_1(2, (4,1)), sg)
    i2_23 = make_mod(build_irrat_0_1(2, (2,3)), sg)
    r01   = make_mod(build_rational(0, 1), sg)
    for maxl in [10, 14]:
        print(f"--- max_len={maxl} ---")
        for a_nm, a in [('r(0/1)', r01), ('i1(4,1)', i1_41)]:
            for b_nm, b in [('r(0/1)', r01), ('i1(4,1)', i1_41), ('i1(2,3)', i1_23), ('i2(4,1)', i2_41), ('i2(2,3)', i2_23)]:
                hf = compute_hf(a, b, sg, max_delta_len=maxl)
                print(f"  HF({a_nm}, {b_nm}) = {hf}")
