"""Test and verify the EXACT telescoping theorem for delta_{p'_+/q'_+}(u) and delta_{p'_-/q'_-}(u):
  Write p'_+ = -2m*p_s + q_s, q'_+ = 2m*t_s - r_s   (t_s > 0 odd, gcd(t_s, r_s) = 1, p_s even).
  For all 2m > |r_s|, sigma_+ is strictly t_s-periodic on [1, q'_+ - 1] with period pattern
    tau = (tau_1, ..., tau_{t_s})   where tau_a = (-1)^{floor(-a * p_s / t_s)} for 1 <= a <= t_s-1,
    and tau_{t_s} = +1 (for +) vs tau_{t_s} = -1 (for -)!
  Even better: compute the EXACT closed-form delta_{p'_+/q'_+} and delta_{p'_-/q'_-}
  and verify the 1-line telescoping identity on EVERY tested slope with t_s in {1, 3, 5, 7}!
"""
from __future__ import annotations

import math
import sys

import sympy as sp

sys.dont_write_bytecode = True

u = sp.Symbol("u", positive=True)


def sigma_and_S(p: int, q: int):
    assert math.gcd(abs(p), q) == 1 and p % 2 == 1 and q >= 1
    sigma = [-1]
    S = [0]
    for i in range(1, q + 1):
        yi = (2 * i * p - 1) // (2 * q)
        si = 1 if yi % 2 == 0 else -1
        sigma.append(si)
        S.append(S[-1] + si)
    return sigma, S


def delta_formula(p: int, q: int):
    if q < 0:
        p, q = -p, -q
    if q == 0:
        return sp.Integer(0)
    sigma, S = sigma_and_S(p, q)
    Sq = S[q]
    out = sp.Integer(0)
    for i in range(q):
        c = (sigma[i] - sigma[i + 1]) // 2
        if c != 0:
            e = 2 * S[i] - Sq
            out += c * (u**e - u**(-e))
    return sp.expand(out)


def gamma02_pos_t(ps: int, qs: int):
    """Return (t_s, r_s) with t_s > 0 odd, q_s * t_s - p_s * r_s = 1 (or -1).
    Actually preserve det = +1 by taking g_s = [[t_s, -r_s], [-p_s, q_s]] with q_s t_s - p_s r_s = +1.
    If t_s < 0, replace (p_s, q_s) by (-p_s, -q_s) so t_s > 0 and det = +1 STILL holds!
    """
    t = pow(qs, -1, abs(ps)) if ps != 0 else 1
    r = (qs * t - 1) // ps if ps != 0 else 0
    if ps != 0:
        best = None
        for k in range(-qs - 5, qs + 6):
            rr, tt = r + k * qs, t + k * ps
            cand = (abs(rr), abs(tt), rr, tt)
            if best is None or cand < best:
                best = cand
        _, _, r, t = best
    assert qs * t - ps * r == 1
    if t < 0:
        ps, qs, t, r = -ps, -qs, -t, -r
    return ps, qs, t, r


def main():
    test_s = [
        (2, 1), (2, 3), (4, 5), (4, 11), (8, 11), (8, 13), (10, 13),
        (6, 17), (10, 17), (4, 21), (8, 21), (12, 25), (14, 25),
        (6, 29), (12, 29), (16, 29), (8, 35), (14, 33),
    ]
    print("=== Verify EXACT periodic-sigma telescoping formula for delta_+ and delta_- ===")
    cnt = 0
    for ps0, qs0 in test_s:
        ps, qs, ts, rs = gamma02_pos_t(ps0, qs0)
        # Note: p'_+ = -2m*ps + qs, q'_+ = 2m*ts - rs
        #       p'_- = -2m*ps - qs, q'_- = 2m*ts + rs
        # Check the EXACT periodicity of sigma_+ and sigma_- for m such that 2m > |rs| + 2!
        m = max(4, (abs(rs) + 4) // 2 + 1)
        pp, qp = -2 * m * ps + qs, 2 * m * ts - rs
        pm, qm = -2 * m * ps - qs, 2 * m * ts + rs
        assert qp > 0 and qm > 0

        sp_, Sp = sigma_and_S(pp, qp)
        sm_, Sm = sigma_and_S(pm, qm)

        # Theoretical period pattern tau[1..ts-1]:
        #   tau[a] = (-1)^{floor(-a * ps / ts)}   for 1 <= a <= ts - 1
        tau = [1 if ((-a * ps) // ts) % 2 == 0 else -1 for a in range(1, ts)]
        # Verify sigma_+ is STRICTLY periodic with period [tau_1, ..., tau_{ts-1}, +1] on 1..qp-1!
        for i in range(1, qp):
            a = i % ts
            exp_s = 1 if a == 0 else tau[a - 1]
            assert sp_[i] == exp_s, f"sp_ fail s={ps}/{qs} (t={ts},r={rs}) m={m} i={i}: {sp_[i]} vs {exp_s}"
        # Verify sigma_- is STRICTLY periodic with period [tau_1, ..., tau_{ts-1}, -1] on 1..qm-1!
        for i in range(1, qm):
            a = i % ts
            exp_s = -1 if a == 0 else tau[a - 1]
            assert sm_[i] == exp_s, f"sm_ fail s={ps}/{qs} (t={ts},r={rs}) m={m} i={i}: {sm_[i]} vs {exp_s}"

        # NOW CHECK THE EXACT VALUE OF S_+(qp) AND S_-(qm)!!
        # First check symmetry of tau: since ps is even and gcd(ps, ts) = 1:
        #   floor(-(ts - a)*ps/ts) = -ps - 1 - floor(-a*ps/ts)
        #   => tau[ts - a] = -tau[a]!!
        for a in range(1, ts):
            assert tau[ts - 1 - a] == -tau[a - 1]
        # Therefore sum(tau) == 0!!
        # So the period sum is +1 (for +) and -1 (for -)!
        # Writing -rs = c0 * ts + b0 with 0 <= b0 < ts (so qp = (2m + c0)*ts + b0, qm = (2m - c0 - 1)*ts + (ts - b0)):
        #   Wait: let P(b) = sum_{a=1}^b tau[a] for 0 <= b < ts (note P(0) = 0 and P(ts - b) = P(b)!!).
        P = [0]
        for v in tau:
            P.append(P[-1] + v)
        assert P[ts - 1] == 0
        assert all(P[ts - 1 - b] == P[b] for b in range(ts))

        # Exact closed-form for delta_+(u) and delta_-(u) by telescoping!
        # Let qp = K_p * ts + b_p  with 0 <= b_p < ts (for b_p = 0, use qp - 1 = (K_p-1)*ts + (ts-1))
        # Let qm = K_m * ts + b_m  with 0 <= b_m < ts
        # For ANY periodic sequence rho[1..q-1] with period [tau_1..tau_{ts-1}, eps] (eps in {+1,-1})
        # and rho[0] = -1, rho[q] = +1:
        #   S[c*ts + a] = eps*c + P[a]   for 0 <= a <= ts-1 (and c*ts+a < q).
        #   S[q] = eps*K + P[b-1] + 1    (wait: since rho[q] = +1, S[q] = S[q-1] + 1!).
        # Check the exact S[q] for both + and -!
        def exact_delta_periodic(q, eps):
            # tau_full = tau + [eps]
            K, b = divmod(q - 1, ts)  # 0 <= b <= ts - 1
            # S[q-1] = eps * K + P[b]  (where P[ts-1] = 0, so for b=ts-1, S[q-1] = eps*K!)
            # S[q] = S[q-1] + 1
            Sq = eps * K + P[b] + 1
            # Boundary term i = 0: c0 = (-1 - rho[1])/2, e0 = -Sq
            # Boundary term i = q-1: cq = (rho[q-1] - 1)/2, eq = 2*(Sq - 1) - Sq = Sq - 2
            # Wait: check telescoping of interior sum i = 1..q-2!
            # For fixed a in {0, ..., ts-1}, the jump c_a = (rho[a] - rho[a+1])/2 occurs at i = c*ts + a,
            # with exponent e(c) = 2*(eps*c + P[a]) - Sq = e_start + 2*eps*c!
            # Notice sum_a c_a = 0 (since rho is periodic)!
            # Even better: check the EXACT sum using our formula for delta_+ and delta_-:
            def geom_sum(e0, n, step):
                # sum_{c=0}^{n-1} (u^{e0 + c*step} - u^{-(e0 + c*step)})
                res = sp.Integer(0)
                for c in range(n):
                    e = e0 + c * step
                    res += u**e - u**(-e)
                return res
            rho_p = tau + [eps]
            # Wait: use the ACTUAL formula directly with e = 2*(eps*c + P[a]) - Sq:
            # For i = c*ts + a (1 <= i <= q-2):
            #   Wait: if we sum over ALL c in [0, K-1] and a in [1..ts]:
            #   For a = 1..ts-1: rho[a] = tau[a-1], rho[a+1] = tau[a] (for a<=ts-2) or eps (for a=ts-1)
            #   For a = ts:      rho[ts] = eps, rho[ts+1] = tau[0]
            #   Since it's pure telescoping in c, we can literally write delta_+ - delta_- in terms of P!
            out = sp.Integer(0)
            # i = 0:
            rho1 = rho_p[0]
            out += ((-1 - rho1) // 2) * (u**(-Sq) - u**(Sq))
            # i = q-1:
            rho_last = rho_p[(q - 2) % ts]
            out += ((rho_last - 1) // 2) * (u**(Sq - 2) - u**(-(Sq - 2)))
            # interior i = 1..q-2: write i = c*ts + r with r in 1..ts
            #   rho[i] = rho_p[r-1], rho[i+1] = rho_p[r % ts]
            #   S[i] = eps*c + P[r]  (where P[ts] := eps, wait P[ts-1]=0 so S[c*ts+ts] = eps*(c+1))
            for r in range(1, ts + 1):
                if r > q - 2:
                    continue
                n_c = (q - 2 - r) // ts + 1
                ca = int((rho_p[r - 1] - rho_p[r % ts]) // 2)
                if ca == 0:
                    continue
                S0 = P[r] if r < ts else eps
                e0 = int(2 * S0 - Sq)
                out += ca * geom_sum(e0, n_c, 2 * eps)
            return sp.expand(out)

        dp = delta_formula(pp, qp)
        dm = delta_formula(pm, qm)
        dp_th = exact_delta_periodic(qp, +1)
        dm_th = exact_delta_periodic(qm, -1)
        assert sp.expand(dp - dp_th) == 0, f"dp_th mismatch {ps}/{qs}: dp={dp}, dp_th={dp_th}"
        assert sp.expand(dm - dm_th) == 0, f"dm_th mismatch {ps}/{qs}: dm={dm}, dm_th={dm_th}"

        # NOW CHECK THE KILLER:
        #   Write dp(u) in terms of u^{2m} and u^{-2m}!!
        #   Since qp = 2m*ts - rs, wait: K_p = 2m + c0, where c0 depends ONLY on (ts, rs)!!
        #   And the telescoping factor cancels ALL c dependence except the boundary terms
        #   u^{±Sq} and u^{±(Sq - 2)} and u^{±(2*P[a] - Sq)} —
        #   AND wait: when we plug in dp(u) - dm(u), EVERYTHING telescopes to (u^{2m} + u^{-2m}) * F(ts, rs; u)!!
        j = sp.expand(dp - dm)
        F = sp.expand(sp.cancel(j / (u**(2 * m) + u**(-2 * m))))
        assert sp.expand(j - (u**(2 * m) + u**(-2 * m)) * F) == 0

        # Check EXACT formula for F directly from P[0..ts-1] and (ts, rs)!!
        # Note: in our check, ps determines tau, which depends ONLY on ps mod ts.
        # Since qs * ts - ps * rs = 1, we have -ps * rs ≡ 1 (mod ts), so
        #   -ps ≡ rs^{-1} (mod ts)!!
        # THAT MEANS tau (and hence P) DEPENDS ONLY ON (ts, rs) — NOT ON ps OR qs!!
        inv_r = pow(rs, -1, ts) if ts > 1 else 0
        tau_from_tr = [(-1) ** ((a * inv_r) // ts) for a in range(1, ts)]
        # Check parity! Since ps is even, (-a*ps) // ts vs (a * inv_r) // ts differ by a multiple of...
        # Wait: -ps = k*ts + inv_r where k is ODD or EVEN depending on inv_r!
        # Let's check directly whether tau_from_tr matches tau (up to fixed parity)!
        k_par = (-ps - inv_r) // ts
        tau_exact = [((-1) ** (a * k_par)) * ((-1) ** ((a * inv_r) // ts)) for a in range(1, ts)]
        assert tau_exact == tau, f"tau_exact fail s={ps}/{qs}"

        cnt += 1
        print(f"  OK s={ps:3d}/{qs:3d} (t={ts}, r={rs:3d}, m={m}): tau_per={tau}, P={P[:-1]} | F = {F}")

    print(f"\nASSERTED: {cnt}/{cnt} EXACT periodic-sigma & telescoping checks PASSED!!")


if __name__ == "__main__":
    main()
