"""For every stored D != 0 case: rebuild both knots, recompute HFK, compare hyperbolic volume / isometry."""
import json,collections
from common import *
from search_d_tangles import rand_tangle
C=from_kht(T_CKMC_WORD,1)
SETS={"ckmc":["ckmc_rows"],"captrivial":["captrivial_rows"],"targeted":["targeted0_rows","targeted1_rows"]}
out={}
for name,files in SETS.items():
    R=[json.loads(l) for f in files for l in open(HERE/f'{f}.jsonl')]
    c=collections.Counter(); uniq=set(); items=[]
    for r in R:
        t1=TanglePD(r["t1"]["pd"],r["t1"]["boundary"])
        t2=C.rotate_ccw(r["c_rotation"]) if name=="targeted" else TanglePD(r["t2"]["pd"],r["t2"]["boundary"])
        A=numerator_glue(t1,t2); B=numerator_glue(t1.mutate(r["mutation"]),t2); A.simplify("global"); B.simplify("global")
        a,_=P.hfk_laurent(A); b,_=P.hfk_laurent(B)
        again=compare(a,b); ok=again is not None and {str(k):v for k,v in again["D"].items()}=={str(k):v for k,v in r["D"].items()}
        c["D reproduced" if ok else "D NOT reproduced"]+=1
        E1,E2=A.exterior(),B.exterior()
        v1,v2=float(E1.volume()),float(E2.volume())
        try: iso=bool(E1.is_isometric_to(E2))
        except Exception: iso=None
        c[{True:"isometric",False:"not isometric",None:"isometry undecided"}[iso]]+=1
        c["equal volume" if abs(v1-v2)<1e-6 else "different volume"]+=1
        # knot pair identified by total Alexander ranks and volume of each side
        key=[]
        for h,v in ((a,v1),(b,v2)):
            tot=collections.Counter()
            for (al,d),n in h.items(): tot[al]+=n
            key.append((tuple(sorted(tot.items())),round(v,5)))
        uniq.add(tuple(sorted(key)))
        items.append(dict(mutation=r["mutation"],t1=r["t1"]["name"],volumes=[v1,v2],solution=[E1.solution_type(),E2.solution_type()],isometric=iso,D_reproduced=ok,crossings=[len(A.crossings),len(B.crossings)]))
    out[name]=dict(cases=len(R),distinct_knot_pairs_by_invariants=len(uniq),counts=dict(c),items=items)
    print(name,len(R),"distinct pairs",len(uniq),dict(c),flush=True)
json.dump(out,open(HERE/'distinct_check.json','w'),indent=1)
