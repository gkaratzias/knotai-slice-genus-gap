"""Per-delta-slice (t+1)-multiplicity on the 541 <=14c pairs, raw vs mirror-normalized."""
import json,collections,snappy
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
C13=json.load(open(ROOT/'v7_open_problems/results/mutant_hfk_law_corrected.json'))
C14=json.load(open(ROOT/'v8_livingston_hunt/results/census_14c_verified_mutants.json'))
P=[(p["hi"],p["lo"]) for p in C13["dg4_pos_pairs"]+C13["dg4_zero_pairs"]]+[(p["hi"],p["lo"]) for p in C14["dg3_pos_pairs"] if (p["hi"],p["lo"])!=("K14n22185","K14n22589")]
cache={}
def get(n):
    if n not in cache: cache[n]={(int(a),int(m)-int(a)):int(v) for (a,m),v in snappy.Link(n.replace("_","")).knot_floer_homology()["ranks"].items()}
    return cache[n]
def mult(c):
    c=[c.get(a,0) for a in range(min(c),max(c)+1)]; k=0
    while len(c)>1:
        q=[0]*(len(c)-1); acc=c[-1]
        for i in range(len(c)-2,-1,-1): q[i]=acc; acc=c[i]-acc
        if acc: break
        c=q; k+=1
    return k
def tot(h):
    o=collections.Counter()
    for (a,d),v in h.items(): o[d]+=v
    return o
raw=collections.Counter(); norm=collections.Counter(); mirrored=bad=0
for x,y in P:
    a,b=get(x),get(y); nb=b
    if tot(a)!=tot(b): nb={(-al,-d):v for (al,d),v in b.items()}; mirrored+=1; bad+=tot(a)!=tot(nb)
    for C,bb in ((raw,b),(norm,nb)):
        for d in {d for _,d in set(a)|set(bb)}:
            diff={al:a.get((al,d),0)-bb.get((al,d),0) for al,dd in set(a)|set(bb) if dd==d}
            diff={k:v for k,v in diff.items() if v}
            if diff: C[mult(diff)]+=1
print("pairs",len(P),"mirrored",mirrored,"still unequal",bad,"raw",dict(raw),"normalized",dict(norm))
