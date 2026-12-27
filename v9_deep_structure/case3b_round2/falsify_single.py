"""Single mutation, larger tangles: look for sign-changing Q(t) or (t+1)-multiplicity < 4 (total or per delta)."""
import json,sys,random,time,collections
sys.dont_write_bytecode=True
from multiprocessing import Process
from slopes import TanglePD,hsum,vsum,vtwist,numerator_glue,HERE
from search_d_tangles import rand_tangle
import test_possibility_b as P
def div(c,r):
    q=[0]*(len(c)-1); acc=c[-1]
    for i in range(len(c)-2,-1,-1): q[i]=acc; acc=c[i]+r*acc
    return q,acc
def analyse(d):
    d={k:v for k,v in d.items() if v}
    if not d: return None
    c=[d.get(a,0) for a in range(min(d),max(d)+1)]; k=0; m=c
    while len(m)>1:
        q,rem=div(m,-1)
        if rem: break
        m=q;k+=1
    if k<4: return k,None
    # Q is D/((t-1)^2 (t+1)^4): divide by exactly (t+1)^4, never by the higher powers
    for r in (1,1,-1,-1,-1,-1): c,rem=div(c,r); assert rem==0
    return k,c
def big(rng):
    while True:
        n1,a=rand_tangle(rng)
        if rng.random()<.6:
            n2,b=rand_tangle(rng); f=rng.choice([hsum,vsum]); a=f(a,b); n1=f"{f.__name__}({n1},{n2})"
            if rng.random()<.3:
                e=rng.choice([1,-1,2,-2]); a=vsum(a,vtwist(e)); n1+=f"*v{e}"
        if a.matching()[1]==0: return n1,a
def work(w):
    rng=random.Random(19000+w); t0=time.time(); c=collections.Counter(); out=open(HERE/f'single_hits{w}.jsonl','w'); last=0
    while time.time()-t0<520:
        try:
            n1,t1=big(rng); n2,t2=big(rng)
            A=numerator_glue(t1,t2)
            if len(A.link_components)!=1: continue
            A.simplify("global")
            if not 14<=len(A.crossings)<=30: continue
            a=None
            for kind in ("R_x","R_y","R_z"):
                B=numerator_glue(t1.mutate(kind),t2); B.simplify("global")
                if len(B.crossings)>32: continue
                if a is None: a,_=P.hfk_laurent(A)
                b,_=P.hfk_laurent(B); c["pairs"]+=1
                tot=collections.Counter(); per=collections.defaultdict(collections.Counter)
                for q in set(a)|set(b):
                    v=a.get(q,0)-b.get(q,0)
                    if v: tot[q[0]]+=v; per[q[1]][q[0]]+=v
                r=analyse(tot)
                if r is None: continue
                c["nonzero"]+=1; flags=[]
                if r[0]<4: flags.append("LOW_TOTAL_%d"%r[0])
                elif min(r[1])<0<max(r[1]): flags.append("MIXED_SIGN")
                for d,p in per.items():
                    s=analyse(p)
                    if s and s[0]<4: flags.append("LOW_SLICE"); break
                    if s and min(s[1])<0<max(s[1]): flags.append("MIXED_SLICE"); break
                for f in flags: c[f]+=1
                if flags: out.write(json.dumps(dict(flags=flags,crossings=[len(A.crossings),len(B.crossings)],mutation=kind,Q=r[1],D=dict(tot),t1=dict(name=n1,pd=t1.pd,boundary=t1.boundary),t2=dict(name=n2,pd=t2.pd,boundary=t2.boundary)))+"\n"); out.flush()
        except Exception as e: c["error "+type(e).__name__]+=1
        if time.time()-last>20: last=time.time(); json.dump(c,open(HERE/f'single_stats{w}.json','w'))
    json.dump(c,open(HERE/f'single_stats{w}.json','w'))
if __name__=="__main__":
    ps=[Process(target=work,args=(i,)) for i in (0,1)]
    for p in ps:p.start()
    for p in ps:p.join()
    t=collections.Counter()
    for i in (0,1): t.update(json.load(open(HERE/f'single_stats{i}.json')))
    print(dict(t))
    H=[json.loads(l) for i in (0,1) for l in open(HERE/f'single_hits{i}.jsonl')]
    for x in sorted(H,key=lambda x:sum(x["crossings"]))[:6]: print(x["flags"],x["crossings"],x["Q"],x["D"])
