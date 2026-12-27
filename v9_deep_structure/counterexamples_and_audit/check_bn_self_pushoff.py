"""Verify the exact minimal intersection count #_min(b_n, b_n^{push}) == 8n - 2
by pushing b_n slightly to its LEFT everywhere along the oriented curve gamma_n:
  - UP (at x=0.3, going +y): left is x=0.2, wait: at corner (0.3, +0.2) turning RIGHT (+x), left is y=+0.25!
  - TOP (at y=+0.2, going +x): left is y=+0.25!
  - DOWN (at x=2n+0.3, going -y): left is x=2n+0.4!
  - BOT (at y=-0.2, going +x): left is y=-0.15!
Let's trace that! Notice the push-off gamma_n' is completely DISJOINT from gamma_n!
Now intersect gamma_n (one period) with ALL T^k(gamma_n') and R T^k(gamma_n')!
"""
from __future__ import annotations

from collections import Counter
from exact_bn_bm_bigons import seg_intersect


def make_bn_pair(n: int):
    # Base curve gamma_n: UP at 0.3, TOP at +0.2, DOWN at 2n+0.3, BOT at -0.2
    gn = [
        ((0.3, -0.2), (0.3, 0.2), "UP"),
        ((0.3, 0.2), (2 * n + 0.3, 0.2), "TOP"),
        ((2 * n + 0.3, 0.2), (2 * n + 0.3, -0.2), "DOWN"),
        ((2 * n + 0.3, -0.2), (4 * n + 0.3, -0.2), "BOT"),
    ]
    # Left pushoff gamma_n':
    #   UP (going +y): left is x = 0.2 (from -0.15 to +0.25)
    #   TOP (going +x): left is y = +0.25 (from 0.2 to 2n+0.4)
    #   DOWN (going -y): left is x = 2n+0.4 (from +0.25 to -0.15)
    #   BOT (going +x): left is y = -0.15 (from 2n+0.4 to 4n+0.2)
    gnp = [
        ((0.2, -0.15), (0.2, 0.25), "UP"),
        ((0.2, 0.25), (2 * n + 0.4, 0.25), "TOP"),
        ((2 * n + 0.4, 0.25), (2 * n + 0.4, -0.15), "DOWN"),
        ((2 * n + 0.4, -0.15), (4 * n + 0.2, -0.15), "BOT"),
    ]
    return gn, gnp


def main():
    for n in range(1, 6):
        gn, gnp = make_bn_pair(n)
        pts = []
        for refl in (False, True):
            for k in range(-4 * n - 4, 4 * n + 4):
                gm = []
                for (x1, y1), (x2, y2), tag in gnp:
                    ax1, ay1 = x1 + 2 * k, y1
                    ax2, ay2 = x2 + 2 * k, y2
                    if refl:
                        gm.append(((-ax1, -ay1), (-ax2, -ay2), "R_" + tag))
                    else:
                        gm.append(((ax1, ay1), (ax2, ay2), tag))
                for s1 in gn:
                    for s2 in gm:
                        ip = seg_intersect(s1, s2)
                        if ip is not None:
                            pts.append((round(ip[0], 3), round(ip[1], 3), ip[2], ip[3], refl, k))
        # Check the count!
        c = Counter((p[2], p[3]) for p in pts)
        print(f"  n={n}: total={len(pts)} (expected 8n-2={8*n-2}) | breakdown={dict(sorted(c.items()))}")
        if n == 1:
            for p in pts:
                print("   ", p)


if __name__ == "__main__":
    main()
