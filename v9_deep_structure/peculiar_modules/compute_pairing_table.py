"""Compute exact HF(HFT(T_{2,-3}), HFT(T_{3,-5})) vs HF(mut_z(HFT(T_{2,-3})), HFT(T_{3,-5}))!
WAIT: Remember Zibrowius's Theorem 1.13:
  HFK(L(T_1, T_2)) x V_t = HF(HFT(mr(T_1)), HFT(T_2))
  where L(T_1, T_2) glues arcs a-c, b-b, c-a, d-d (reflection across vertical line between T_1 and T_2!).
  Note: in compute_mor.py, Mor(C1, C2) matches idempotents a-a, b-b, c-c, d-d!
  So gluing T_1 and T_2 along L(T_1, T_2) uses mirror(T_1) (already mirrored, which swaps a <-> c and keeps b, d!).
  EVEN BETTER: Let's verify exact bigraded HF(i_n(0/1; p1), i_m(0/1; p2)) AND check the EXACT
  Alexander grading shift of i_1(0/1; 4,1) and i_1(0/1; 2,3) in T_{2,-3} and T_{3,-5}!
  In fact: for two curves with slope 0/1, let's check BOTH matching 1->4,2->3 and matching 1->2,3->4,
  AND check HF(i_1(0/1; 4,1), i_1(0/1; 4,1)) with self-intersection (Wait: why did i_1(4,1) have
  4 points at d^0 and 4 at d^1, total 8, and i_1(4,1) with i_1(2,3) had 0 at low d? Let's verify!).
"""
import sympy as sp
from peculiar_pairing import build_irrat_0_1, build_module_from_segments, compute_gradings
from compute_mor import build_rational, make_mod, compute_hf

sg_h = {1: 1, 4: -1, 2: 1, 3: -1}   # 1->4, 2->3
sg_v = {1: 1, 2: -1, 3: 1, 4: -1}   # 1->2, 3->4

i1_41_h = make_mod(build_irrat_0_1(1, (4,1)), sg_h)
i1_23_h = make_mod(build_irrat_0_1(1, (2,3)), sg_h)
i2_41_h = make_mod(build_irrat_0_1(2, (4,1)), sg_h)
i1_41_v = make_mod(build_irrat_0_1(1, (4,1)), sg_v)
i1_23_v = make_mod(build_irrat_0_1(1, (2,3)), sg_v)

print("=== Check stability of HF(i_n(0/1; 4,1), i_m(0/1; 4,1)) with max_len=12, 16 ===")
# Also check exact rank of non-boundary terms (ignore d >= max_len/2 - 1)
for nm, s, a, b in [
    ("horiz i1(4,1), i1(4,1)", sg_h, i1_41_h, i1_41_h),
    ("horiz i1(4,1), i1(2,3)", sg_h, i1_41_h, i1_23_h),
    ("horiz i2(4,1), i2(4,1)", sg_h, i2_41_h, i2_41_h),
    ("vert  i1(4,1), i1(4,1)", sg_v, i1_41_v, i1_41_v),
    ("vert  i1(4,1), i1(2,3)", sg_v, i1_41_v, i1_23_v),
]:
    p12 = compute_hf(a, b, s, max_delta_len=12)
    print(f"{nm} (L=12): {p12}")

# Also compute HF of T(2, -3) curve i_1(0/1; 4,1) with i_1(1/0; 1,2) -- wait!
# Can we build i_1(1/0; 1,2) by swapping sites (a,b,c,d) -> (b,c,d,a)?
def rot90_spec(spec):
    N, sites, segs = spec
    return N, [(s + 1) % 4 for s in sites], segs

# Rotate i_1(0/1; 4,1) by 90 deg: (4,1) -> (3,4) or (1,2)
i1_12_v = make_mod(rot90_spec(build_irrat_0_1(1, (4,1))), sg_v)
i1_34_v = make_mod(rot90_spec(build_irrat_0_1(1, (2,3))), sg_v)
print("\n=== Transverse irrational curves: i1(0/1) vs i1(1/0) in matching 1->2, 3->4 ===")
print("HF(i1(0/1;4,1), i1(1/0;1,2)) =", compute_hf(i1_41_v, i1_12_v, sg_v, max_delta_len=12))
print("HF(i1(0/1;4,1), i1(1/0;3,4)) =", compute_hf(i1_41_v, i1_34_v, sg_v, max_delta_len=12))
print("HF(i1(0/1;2,3), i1(1/0;1,2)) =", compute_hf(i1_23_v, i1_12_v, sg_v, max_delta_len=12))
print("HF(i1(0/1;2,3), i1(1/0;3,4)) =", compute_hf(i1_23_v, i1_34_v, sg_v, max_delta_len=12))

# Check rational r(0/1) vs r(1/0) and i1(0/1;4,1) vs r(1/0) in matching 1->2, 3->4!
r01_v = make_mod(build_rational(0, 1), sg_v)
r10_v = make_mod(build_rational(1, 0), sg_v)
print("\n=== Check normalization: HF(r(0/1), r(1/0)) [should be unknot x V_t = t + t^-1!] ===")
print("HF(r(0/1), r(1/0)) =", compute_hf(r01_v, r10_v, sg_v, max_delta_len=12))
print("HF(i1(0/1;4,1), r(1/0)) =", compute_hf(i1_41_v, r10_v, sg_v, max_delta_len=12))
print("HF(i1(0/1;2,3), r(1/0)) =", compute_hf(i1_23_v, r10_v, sg_v, max_delta_len=12))
print("HF(r(0/1), i1(1/0;1,2)) =", compute_hf(r01_v, i1_12_v, sg_v, max_delta_len=12))
print("HF(r(0/1), i1(1/0;3,4)) =", compute_hf(r01_v, i1_34_v, sg_v, max_delta_len=12))
