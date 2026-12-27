"""Pure case 3b with general tangles: V x D pairs whose ONLY parallel slopes are H-class (no pretzel-only T1)."""
import json,collections,sys,random,time
sys.dont_write_bytecode=True
from slopes import TanglePD,numerator_glue,HERE
from fix_slopes import cls,neg
from search_d_tangles import mult
import test_possibility_b as P
H=json.load(open(HERE/'all_hits.json')); R=json.load(open(HERE/'vd_slopes.json'))["pairs"]
V={};D={}
for r in R:
    x=H[r["hit_index"]]
    V[json.dumps([x["t1"]["pd"],x["t1"]["boundary"]])]=(r["t1_slopes"],x["t1"]["name"])
    D[json.dumps([x["t2"]["pd"],x["t2"]["boundary"]])]=(r["t2_slopes"],x["t2"]["name"])
for w in json.load(open(HERE/'d_tangles_with_H_slope.json')):
    D.setdefault(json.dumps(w["tangle"]),(w["slopes"],"pool"))
pairs=[]
for a,(sa,na) in V.items():
    for b,(sb,nb) in D.items():
        par=[s for s in sa if neg(s) in sb]
        if par and all(cls(s)=="H" for s in par): pairs.append((a,b,na,nb,par))
random.Random(7).shuffle(pairs)
print("V",len(V),"D",len(D),"pure-H pairs available",len(pairs),flush=True)
c=collections.Counter(); hits=[]; t0=time.time(); usedV=set(); usedD=set()
for a,b,na,nb,par in pairs:
    if time.time()-t0>500: break
    t1=TanglePD(*json.loads(a)); T2=TanglePD(*json.loads(b))
    A=numerator_glue(t1,T2)
    if len(A.link_components)!=1: continue
    A.simplify("global")
    if len(A.crossings)>30: c["skipped large"]+=1; continue
    h,_=P.hfk_laurent(A); c["tangle pairs"]+=1; usedV.add(a); usedD.add(b)
    for k in ("R_x","R_y","R_z"):
        B=numerator_glue(t1.mutate(k),T2); B.simplify("global"); g,_=P.hfk_laurent(B); c["mutant pairs"]+=1
        diff={q:h.get(q,0)-g.get(q,0) for q in set(h)|set(g) if h.get(q,0)!=g.get(q,0)}
        if diff:
            m=mult(diff); c[f"D nonzero mult {m}"]+=1
            hits.append(dict(mult=m,kind=k,parallel=par,t1=json.loads(a),t2=json.loads(b),names=[na,nb],diff=[[x,y,v] for (x,y),v in diff.items()]))
        elif c["mutant pairs"]%10==0:
            try: c["zero sample: knots same" if A.exterior().is_isometric_to(B.exterior()) else "zero sample: knots distinct"]+=1
            except Exception: c["zero sample: undecided"]+=1
print(dict(c),"distinct V",len(usedV),"distinct D",len(usedD))
json.dump(dict(counts=dict(c),hits=hits),open(HERE/'pure3b_general.json','w'))
