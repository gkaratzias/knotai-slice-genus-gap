"""python run_generic.py ckmc|captrivial SECONDS. N(T1+T2) vs N(mu T1+T2), T2 = the generic tangle."""
import sys,json,random,time,collections
from common import *
from search_d_tangles import rand_tangle
from slopes import Q,rank
mode=sys.argv[1]; LIMIT=float(sys.argv[2]); rng=random.Random(42 if mode=="ckmc" else 43); t0=time.time()
c=collections.Counter(); rows=open(HERE/f'{mode}_rows.jsonl','w'); stats=HERE/f'{mode}_stats.json'
def simple_T1():
    k=rng.random()
    if k<.35:
        while True:
            a,b=rng.randint(-4,4),rng.randint(1,4)
            if a: 
                from math import gcd
                if gcd(a,b)==1: return f"Q({a}/{b})",Q(a,b)
    if k<.65: p,q=rng.choice([-5,-4,-3,-2,2,3,4,5]),rng.choice([-5,-4,-3,-2,2,3,4,5]); return f"P({p},{q})",pretzel_tangle(p,q)
    while True:
        n,t=rand_tangle(rng)
        if t.matching()[1]==0 and len(t.pd)<=14: return n,t
def unknot_fillings(T):
    out=[]
    for a,b in [(1,1),(-1,1),(1,2),(-1,2),(2,1),(-2,1),(1,3),(-1,3),(3,1),(-3,1),(2,3),(-2,3),(3,2),(-3,2)]:
        L=numerator_glue(Q(a,b),T)
        if len(L.link_components)!=1: continue
        L.simplify("global")
        if rank(L)==1: out.append(f"{a}/{b}")
    return out
def cap_trivial():
    while True:
        n,t=rand_tangle(rng)
        if not n.startswith("B") or t.matching()[1] or len(t.pd)>18: continue
        u=unknot_fillings(t)
        if 1<=len(u)<=2: return n,t,u
if mode=="ckmc":
    C=from_kht(T_CKMC_WORD,1); partners=[(f"T_CKMC rot{k}",C.rotate_ccw(k),None) for k in range(4)]
while time.time()-t0<LIMIT:
    try:
        if mode=="ckmc": n2,t2,u=rng.choice(partners)
        else: n2,t2,u=cap_trivial()
        for _ in range(1 if mode=="ckmc" else 6):
            n1,t1=simple_T1()
            A=numerator_glue(t1,t2)
            if len(A.link_components)!=1: continue
            A.simplify("global")
            if len(A.crossings)>55: continue
            a,_=P.hfk_laurent(A)
            for kind in ("R_x","R_y","R_z"):
                B=numerator_glue(t1.mutate(kind),t2); B.simplify("global")
                b,_=P.hfk_laurent(B); c["mutant pairs"]+=1
                r=compare(a,b)
                if r is None: continue
                c["D nonzero"]+=1
                for f in r["flags"]: c[f]+=1
                r.update(mutation=kind,crossings=[len(A.crossings),len(B.crossings)],unknot_fillings=u,
                         t1=dict(name=n1,pd=t1.pd,boundary=t1.boundary),t2=dict(name=n2,pd=t2.pd,boundary=t2.boundary))
                rows.write(json.dumps(r)+"\n"); rows.flush()
            json.dump(dict(c),open(stats,'w'))
    except Exception as e: c["error "+type(e).__name__]+=1
json.dump(dict(c),open(stats,'w')); print(dict(c))
