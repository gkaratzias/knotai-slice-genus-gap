import json
from common import *
from slopes import Q,rank
# 1) documented example l2.x1.y0.u1 (two top ends) is a rational tangle of slope 2
T=from_kht("l2.x1.y0.u1",2)
prof=lambda T:[rank(numerator_glue(Q(a,b),T)) if len(numerator_glue(Q(a,b),T).link_components)==1 else None for a,b in [(1,1),(-1,1),(1,2),(3,1),(1,3),(2,3),(-3,2),(5,2)]]
p=prof(T); print("example",T.matching(),p)
for k in range(4):
    for sl in [(2,1),(-2,1),(1,2),(-1,2)]:
        if prof(Q(*sl))==p: print("  matches rational tangle",sl,"boundary rotation",k)
    T=T.rotate_ccw(1); p=prof(T)
C=from_kht(T_CKMC_WORD,1)
print("T_CKMC crossings",len(C.pd),"matching",C.matching())
