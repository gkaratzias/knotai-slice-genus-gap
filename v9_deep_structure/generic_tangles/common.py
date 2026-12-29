"""kht++ tangle words -> TanglePD, and the D(t) analysis used in the generic-tangle tests."""
import sys,collections
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent/'lemma_d_hunt'),str(HERE.parent/'case3b_round2')]; sys.dont_write_bytecode=True
from hunt_lemma_d import TanglePD,numerator_glue,vsum,vtwist,hsum,pretzel_tangle
import test_possibility_b as P

def from_kht(word,top):
    """Slices top to bottom. l/r = cap (adds strands i,i+1), u = cup, x/y = crossing with over-strand from top left/right."""
    par={}
    def find(a):
        while par.get(a,a)!=a: a=par[a]
        return a
    n=[0]
    def new(): n[0]+=1; return n[0]
    tops=[new() for _ in range(top)]; cur=list(tops); pd=[]
    for s in word.replace("\n","").split("."):
        if not s: continue
        c,i=s[0],int(s[1:])
        if c in "lr": e=new(); cur[i:i]=[e,e]
        elif c=="u": par[find(cur[i])]=find(cur[i+1]); del cur[i:i+2]
        else:
            TL,TR=cur[i],cur[i+1]; BL,BR=new(),new()
            pd.append([BL,BR,TR,TL] if c=="x" else [BR,TR,TL,BL]); cur[i],cur[i+1]=BL,BR
    ends=tops+cur; assert len(ends)==4
    pd=[[find(e) for e in q] for q in pd]
    if top==1:   # counterclockwise: bottom b0,b1,b2 then the top end
        t,b0,b1,b2=[find(e) for e in ends]; boundary=[b0,b1,t,b2]
    else:        # two top, two bottom
        a,b,c,d=[find(e) for e in ends]; boundary=[c,d,a,b]
    lab={e:k+1 for k,e in enumerate(sorted({x for q in pd for x in q}|set(boundary)))}
    return TanglePD([[lab[x] for x in q] for q in pd],[lab[x] for x in boundary])

T_CKMC_WORD="""l1.l2.r3.r4.l5.
y4.y3.y2.y4.y1.y3.
y0.y2.y4.y1.y3.y0.y2.y4.y1.y3.
y0.y2.y4.y1.y3.y0.y2.y4.y1.y3.
x5.x5.u4.x4.u5.
y0.y2.y1.y0.
x3.x3.u2.x2.u3"""

def div(c,r):
    q=[0]*(len(c)-1); acc=c[-1]
    for i in range(len(c)-2,-1,-1): q[i]=acc; acc=c[i]+r*acc
    return q,acc
def analyse(d):
    """(multiplicity of t+1, Q = d/((t-1)^2 (t+1)^4) or None)"""
    d={k:v for k,v in d.items() if v}
    if not d: return None
    c=[d.get(a,0) for a in range(min(d),max(d)+1)]; k=0; m=c
    while len(m)>1:
        q,rem=div(m,-1)
        if rem: break
        m=q; k+=1
    if k<4: return k,None
    for r in (1,1,-1,-1,-1,-1): c,rem=div(c,r); assert rem==0
    return k,c
def compare(a,b):
    tot=collections.Counter(); per=collections.defaultdict(collections.Counter)
    for q in set(a)|set(b):
        v=a.get(q,0)-b.get(q,0)
        if v: tot[q[0]]+=v; per[q[1]][q[0]]+=v
    if not per: return None
    flags=[]
    if any(sum(p.values()) for p in per.values()): flags.append("DELTA_NOT_INVARIANT")
    for name,p in [("total",tot)]+[("slice",p) for p in per.values()]:
        r=analyse(p)
        if r is None: continue
        if r[0]<4: flags.append(f"LOW_{name}_{r[0]}")
        elif min(r[1])<0<max(r[1]): flags.append("MIXED_"+name)
    r=analyse(tot)
    return dict(flags=sorted(set(flags)),mult=r and r[0],Q=r and r[1],D={k:v for k,v in tot.items() if v},delta_P=[[x,y,v] for x,p in per.items() for y,v in []] or [[al,d,v] for d,p in per.items() for al,v in p.items() if v])
