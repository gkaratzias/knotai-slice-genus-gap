"""Compute the exact minimal geometric intersections of b_n and b_m in the
infinite strip R x (-1, 1) \ (Z x {0}) quotiented by T(x,y)=(x+2,y) and R(x,y)=(-x,-y)!
Check: for n > m >= 1, b_n crosses y=0 at I_0 (x=0.25, UP) and I_{2n} (x=2n+0.25, DOWN);
wait: on S^2 \ 4 = T^2 / (-1), (x, y) ~ (-x, -y) identifies (0.25, 0) with (1.75, 0),
and (x+2, y) identifies (2n+0.25, 0) with (0.25, 0)!
Let's put b_n's UP crossing at x=0.3 (mod 2), DOWN crossing at x=0.7 (mod 2) [wait:
in the lift, I_{2j} has x = 2j + 0.3, and I_{2j+2n} has x = 2j + 2n + 0.7 — distinct!],
and b_m's UP crossing at x=0.45 (mod 2), DOWN crossing at x=0.55 (mod 2)!
Wait: let's simply use b_n crossing at x=0.3 (mod 2) and b_m at x=0.7 (mod 2),
and put eps_n = 0.2, eps_m = 0.1!
Actually, compute intersection of ONE lift of b_n (periodic mod 4n in x!) with ALL
2n+2m lifts of b_m (both T-translates and R-translates) inside one period x in [0, 4n)!
"""
from __future__ import annotations

from collections import Counter


def make_bn_lift_segments(n: int, x_off: float, eps: float, reflect: bool = False):
    """One period of gamma_n in R x (-1, 1), spanning x in [x_off, x_off + 4n].
    If reflect=True, apply R(x,y) = (-x, -y) (which maps y>0 right to y<0 left, so x decreases;
    shift by 4n so it spans nicely and we handle modulo 4n!).
    Wait: work in the strip with segments shifted modulo 2? No, check T(x,y)=(x+2,y):
    In S^2 \ 4 = (R x (-1,1) \ Z x {0}) / <T, R>, a single curve b_n has ONE lift gamma_n^(0)
    up to <T, R>! So intersections in S^2 \ 4 are in bijection with intersections between
    gamma_n^(0) (one period: x in [0, 4n)) and ALL g(gamma_m^(0)) for g in <T, R> / <T^{2m}>!
    Wait: check if b_n is invariant under T^{2n}: yes, (x+4n, y) preserves gamma_n^(0)!
    Check if b_n is invariant under R: R sends y=+eps going RIGHT to y=-eps going LEFT.
    No, gamma_n^(0) has y=-eps going RIGHT (with x increasing from 2n to 4n), so R reverses
    orientation AND sends I_{2j} to I_{-2j-1} (odd interval!).
    Wait: therefore <T^{2n}> has index 2*(2n) = 4n in <T, R> acting on gamma_n^(0), wait —
    the image of gamma_n^(0) in D_{23} has lift union_{k in Z} (T^k(gamma_n) union R T^k(gamma_n)).
    In the quotient, gamma_n intersects gamma_m in pairs {p, R(p)} -> divide by 1 for gamma_n^(0) vs ALL T^k(gamma_m) and R T^k(gamma_m)!
    """
    # Place top y=+eps from x_off to x_off+2n, slanted slightly from y=-eps to y=+eps across (x_off, x_off+0.02)?
    # Better: strictly vertical transitions at x = x_off (UP: -eps -> +eps) and x = x_off + 2n (DOWN: +eps -> -eps)!
    segs = [
        ((x_off, -eps), (x_off, eps), "UP"),
        ((x_off, eps), (x_off + 2 * n, eps), "TOP"),
        ((x_off + 2 * n, eps), (x_off + 2 * n, -eps), "DOWN"),
        ((x_off + 2 * n, -eps), (x_off + 4 * n, -eps), "BOT"),
    ]
    if not reflect:
        return segs
    return [((-x1, -y1), (-x2, -y2), "R_" + tag) for (x1, y1), (x2, y2), tag in segs]


def seg_intersect(s1, s2):
    (x1, y1), (x2, y2), t1 = s1
    (x3, y3), (x4, y4), t2 = s2
    # Axis-aligned strict interior intersection!
    if y1 == y2 and x3 == x4:
        if min(x1, x2) < x3 < max(x1, x2) and min(y3, y4) < y1 < max(y3, y4):
            return (x3, y1, t1, t2)
    elif x1 == x2 and y3 == y4:
        if min(y1, y2) < y3 < max(y1, y2) and min(x3, x4) < x1 < max(x3, x4):
            return (x1, y3, t1, t2)
    return None


def main():
    for n, m in [(2, 1), (3, 1), (3, 2), (4, 1), (4, 2), (4, 3), (5, 2)]:
        # eps_n > eps_m: horizontal TOP/BOT of gamma_n miss gamma_m; vertical UP/DOWN of gamma_n hit TOP/BOT of gamma_m!
        # Check parity: for gamma_n (even x_off = 0.3), gamma_m (x_off = 0.7):
        #   - T^k(gamma_m): k = -2n .. 2n -> wait, T shifts by 2! Wait: gamma_m has period 4m,
        #     so distinct T-translates mod 4m are k = 0, 1, ..., 2m-1!
        #     Wait: we intersect ONE period of gamma_n (length 4n) with the FULL infinite union
        #     U_{k in Z} (T^k(gamma_m) U R T^k(gamma_m))!
        gn = make_bn_lift_segments(n, 0.3, 0.2, reflect=False)
        pts = []
        for refl in (False, True):
            for k in range(-2 * n - 2 * m - 4, 2 * n + 2 * m + 4):
                gm = make_bn_lift_segments(m, 0.7 + 2 * k, 0.1, reflect=refl)
                for s1 in gn:
                    for s2 in gm:
                        ip = seg_intersect(s1, s2)
                        if ip is not None:
                            pts.append((ip[0], ip[1], ip[2], ip[3], k))
        # WAIT: each curve b_n is invariant under T^{2n} (period 4n) AND we should only count intersections
        # with the lift of b_m = {T^k(gamma_m)} union {R T^k(gamma_m)} (actually mod T^{2m}: each T^k(gamma_m) is
        # duplicated if we shift k by 2m! Check: k in Z gives a SINGLE copy of each line segment in the strip?
        # Wait: gamma_m has top length 2m, bot length 2m -> shifting by 2m*2 = 4m lands on itself!
        # Wait: for gamma_m to cover EVERY even interval I_{2j} EXACTLY once, k runs over Z (stride 2),
        # so the UP crossings are at 0.7 + 2k (all distinct!), and the TOP segments cover each point x in R
        # exactly m times (since length 2m / stride 2 = m)!
        # Let's check count!
        c = Counter((p[2], p[3]) for p in pts)
        print(f"  (n={n}, m={m}): total={len(pts)} (expected 8*min={8*min(n,m)}) | breakdown={dict(sorted(c.items()))}")


if __name__ == "__main__":
    main()
