"""Targeted T_CKMC search. T_CKMC (rot0) has curves at slopes 0, 1/2, 1/0; T1 is built to carry parallel ones."""
import sys,json,random,time,collections
from common import *
from search_d_tangles import rand_tangle
w=int(sys.argv[1]); LIMIT=float(sys.argv[2]); rng=random.Random(700+w); t0=time.time()
C=from_kht(T_CKMC_WORD,1); c=collections.Counter(); seen=set()
rows=open(HERE/f'targeted{w}_rows.jsonl','w'); stats=HERE/f'targeted{w}_stats.json'
tw=[-7,-5,-4,-3,-2,2,3,4,5,7]
def base():
    k=rng.random()
    if k<.3: p=(rng.choice(tw),rng.choice(tw)); return "pretz2",f"P{p}",pretzel_tangle(*p)
    if k<.55: p=tuple(rng.choice(tw[1:-1]) for _ in range(3)); return "pretz3",f"P{p}",pretzel_tangle(*p)
    while True:
        n,t=rand_tangle(rng)
        if t.matching()[1]==0 and len(t.pd)<=14: return "random",n,t
def T1():
    fam,n,t=base()
    r=rng.choice([0,1,1,1]); t=t.rotate_ccw(r); n+=f".rot{r}"
    mode=rng.choice(["none","none","h","vv-","vv+"])
    if mode=="h": e=rng.choice([1,-1]); t=hsum(t,vtwist(e)); n+=f"+{e}"
    elif mode.startswith("vv"):
        e=-1 if mode=="vv-" else 1; t=vsum(vsum(t,vtwist(e)),vtwist(e)); n+=f"*v{e}*v{e}"
    return f"{fam}/r{r}/{mode}",n,t
while time.time()-t0<LIMIT:
    try:
        fam,n,t=T1()
        if n in seen or t.matching()[1]: continue
        seen.add(n)
        rot=rng.choice([0,0,0,1]); t2=C.rotate_ccw(rot)
        A=numerator_glue(t,t2)
        if len(A.link_components)!=1: continue
        A.simplify("global")
        if len(A.crossings)>55: continue
        a,_=P.hfk_laurent(A); c["tangle pairs"]+=1; c[f"tried {fam} C{rot}"]+=1; hit=False
        for kind in ("R_x","R_y","R_z"):
            B=numerator_glue(t.mutate(kind),t2); B.simplify("global")
            b,_=P.hfk_laurent(B); c["mutant pairs"]+=1
            r=compare(a,b)
            if r is None: continue
            hit=True; c["D nonzero"]+=1
            for f in r["flags"]: c[f]+=1
            r.update(mutation=kind,crossings=[len(A.crossings),len(B.crossings)],family=fam,c_rotation=rot,
                     t1=dict(name=n,pd=t.pd,boundary=t.boundary))
            rows.write(json.dumps(r)+"\n"); rows.flush()
        if hit: c[f"hit {fam} C{rot}"]+=1
        json.dump(dict(c),open(stats,'w'))
    except Exception as e: c["error "+type(e).__name__]+=1
json.dump(dict(c),open(stats,'w'))
