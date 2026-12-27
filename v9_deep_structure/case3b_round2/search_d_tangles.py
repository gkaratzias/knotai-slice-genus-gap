import sys,random,time,collections,json
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'lemma_d_hunt')); sys.dont_write_bytecode=True
from multiprocessing import Process
import test_possibility_b as P
from hunt_lemma_d import TanglePD,pretzel_tangle,hsum,vsum,vtwist,b3_tangle,b4_capped_tangle,numerator_glue

def rword(rng,lo,hi,gens):
    while True:
        w=[rng.choice(gens) for _ in range(rng.randint(lo,hi))]
        if all(w[i]!=-w[i+1] for i in range(len(w)-1)): return w
def rand_tangle(rng):
    tw=lambda: rng.choice([-5,-4,-3,-2,2,3,4,5])
    k=rng.randrange(6)
    if k==0: n,t="pretz",pretzel_tangle(tw(),tw())
    elif k==1: n,t="pretz3",pretzel_tangle(tw(),tw(),tw())
    elif k==2:
        a,b,c,d=tw(),tw(),tw(),tw(); n,t="mont",hsum(vsum(pretzel_tangle(a,b),vtwist(c)),vtwist(d))
    elif k==3:
        w=rword(rng,4,9,[1,-1,2,-2]); n,t=f"B3{w}",b3_tangle(w,close_strand=rng.choice([0,2]))
    elif k==4:
        w=rword(rng,4,6,[1,-1,2,-2]); b=b3_tangle(w,close_strand=rng.choice([0,2])); p=pretzel_tangle(tw(),tw())
        n,t=f"B3P{w}",(hsum if rng.random()<.5 else vsum)(b,p)
    else:
        w=rword(rng,5,8,[1,-1,2,-2,3,-3]); caps=[(1,2),(2,3),(0,1)]
        n,t=f"B4{w}",b4_capped_tangle(w,cap_top=rng.choice(caps),cap_bot=rng.choice(caps))
    if rng.random()<.4: t=vsum(t,vtwist(rng.choice([1,-1])))
    return n,t
def mult(diff):
    by=collections.Counter()
    for (a,d),v in diff.items(): by[a]+=v
    c=[by[a] for a in range(min(by),max(by)+1)]
    while c and c[0]==0: c.pop(0)
    while c and c[-1]==0: c.pop()
    if not c: return "D=0 but delta-split differs"
    k=0
    while len(c)>1 and sum(v*(-1)**i for i,v in enumerate(c))==0:
        q=[c[0]]
        for v in c[1:-1]: q.append(v-q[-1])
        assert q[-1]==c[-1]; c=q; k+=1
    return k
def work(w):
    rng=random.Random(1000+w); t0=time.time()
    pool=P.make_d_pool(random.Random(500+w))
    others=[]
    stats=collections.Counter(); out=open(HERE/f'hits{w}.jsonl','w'); last=0; n=0
    while time.time()-t0<540:
        try:
            n1,t1=rand_tangle(rng); m1,cl=t1.matching()
            if cl: continue
            control=rng.random()<.2
            if control:
                n2,t2=rand_tangle(rng); m2,c2=t2.matching()
                if c2 or m2=="D": continue
            else:
                n2,t2=rng.choice(pool); m2="D"
            A=numerator_glue(t1,t2)
            if len(A.link_components)!=1: continue
            A.simplify("basic")
            if not 9<=len(A.crossings)<=24: continue
            a=None
            for kind in ("R_x","R_y","R_z"):
                B=numerator_glue(t1.mutate(kind),t2); B.simplify("basic")
                if len(B.link_components)!=1 or len(B.crossings)>26: continue
                if a is None: a,_=P.hfk_laurent(A)
                b,_=P.hfk_laurent(B); n+=1
                grp=("control " if control else "D ")+m1+m2
                stats[grp+" pairs"]+=1
                if n%100==0:
                    try: stats[grp+(" sample_same" if A.exterior().is_isometric_to(B.exterior()) else " sample_distinct")]+=1
                    except Exception: stats[grp+" sample_undecided"]+=1
                diff={k:a.get(k,0)-b.get(k,0) for k in set(a)|set(b) if a.get(k,0)!=b.get(k,0)}
                if diff:
                    k=mult(diff); stats[f"{grp} HIT mult {k}"]+=1
                    out.write(json.dumps(dict(group=grp,mult=k,kind=kind,t1=[n1,t1.pd,t1.boundary],t2=[n2,t2.pd,t2.boundary]))+"\n"); out.flush()
        except Exception as e: stats["error "+type(e).__name__]+=1
        if time.time()-last>30:
            last=time.time(); json.dump(dict(stats),open(HERE/f'stats{w}.json','w'))
    json.dump(dict(stats),open(HERE/f'stats{w}.json','w'))
if __name__=="__main__":
    ps=[Process(target=work,args=(i,)) for i in range(2)]
    for p in ps:p.start()
    for p in ps:p.join()
    tot=collections.Counter()
    for i in range(2): tot.update(json.load(open(HERE/f'stats{i}.json')))
    for k in sorted(tot): print(k,tot[k])
