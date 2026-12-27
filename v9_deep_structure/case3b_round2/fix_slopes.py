"""The fit cannot tell one rational curve at a Farey mediant from two weight-2 slopes at its parents
(they differ only at the parallel filling, where the values coincide). The rational curve must lie in the
matching class of the tangle (Alexander grading), so merge such pairs. Rewrites the classification."""
import json,collections
from pathlib import Path
HERE=Path(__file__).resolve().parent
CLS={(0,1):"H",(1,0):"V",(1,1):"D"}
def pq(s): return tuple(map(int,s.split("/")))
def cls(s): p,q=pq(s); return CLS[(p%2,q%2)]
def neg(s): p,q=pq(s); return s if q==0 else f"{-p}/{q}"
def fix(sl,matching):
    sl={s:int(round(w)) for s,w in sl.items()}
    odd=[s for s,w in sl.items() if w%4==2]
    if len(odd)==1 and cls(odd[0])==matching: return sl,True
    if len(odd)==2:
        (a,b),(c,d)=map(pq,odd)
        for x,y in ((c,d),(-c,-d)):
            if abs(a*y-b*x)==1:
                p,q=a+x,b+y
                if q<0: p,q=-p,-q
                m=f"{p}/{q}"
                if cls(m)==matching:
                    for s in odd:
                        sl[s]-=2
                        if not sl[s]: del sl[s]
                    sl[m]=sl.get(m,0)+2
                    return sl,True
    return sl,False
if __name__=="__main__":
    V=json.load(open(HERE/'vd_slopes.json'))["pairs"]
    c=collections.Counter(); rows=[]
    for r in V:
        a,oa=fix(r["t1_slopes"],"V"); b,ob=fix(r["t2_slopes"],"D")
        if not (oa and ob): c["inconsistent"]+=1; continue
        par=sorted({cls(s) for s in a if neg(s) in b}); c["+".join(par) or "none"]+=1
        rows.append(dict(r,t1_slopes=a,t2_slopes=b,parallel_classes=par))
    c["slopes unresolved"]=250-len(V)
    print(dict(c))
    json.dump(dict(counts=dict(c),pairs=rows),open(HERE/'vd_slopes.json','w'),separators=(',',':'))
    W=json.load(open(HERE/'d_tangles_with_H_slope.json')); keep=[]; bad=0
    for w in W:
        s,ok=fix(w["slopes"],"D"); bad+=not ok
        if ok and any(cls(k)=="H" for k in s): keep.append(dict(w,slopes=s))
    print("D-tangles with a genuine H-class curve:",len(keep),"inconsistent",bad)
    json.dump(keep,open(HERE/'d_tangles_with_H_slope.json','w'))
