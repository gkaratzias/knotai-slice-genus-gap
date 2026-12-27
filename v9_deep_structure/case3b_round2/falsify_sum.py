"""Is Q(t)=D/((t-1)^2(t+1)^4) of fixed sign for ALL mutation-equivalent pairs? Test connected sums K1#K2 vs K1'#K2'."""
import json,sys,collections,itertools
sys.dont_write_bytecode=True
from slopes import TanglePD,numerator_glue,HERE
import test_possibility_b as P
H=json.load(open(HERE/'all_hits.json'))
def knots(x):
    t1=TanglePD(x["t1"]["pd"],x["t1"]["boundary"]); t2=TanglePD(x["t2"]["pd"],x["t2"]["boundary"])
    A=numerator_glue(t1,t2); B=numerator_glue(t1.mutate(x["mutation"]),t2); A.simplify("global"); B.simplify("global"); return A,B
def ranks(L):
    a,_=P.hfk_laurent(L); c=collections.Counter()
    for (al,d),v in a.items(): c[al]+=v
    return dict(c)
def Q(D):
    D={k:v for k,v in D.items() if v}
    if not D: return [0]
    c=[D.get(a,0) for a in range(min(D),max(D)+1)]
    for r in (1,1,-1,-1,-1,-1):
        q=[0]*(len(c)-1); acc=c[-1]
        for i in range(len(c)-2,-1,-1): q[i]=acc; acc=c[i]+r*acc
        assert acc==0; c=q
    return c
def add(a,b,s=1):
    r=collections.Counter(a)
    for k,v in b.items(): r[k]+=s*v
    return r
def mul(a,b):
    r=collections.Counter()
    for i,x in a.items():
        for j,y in b.items(): r[i+j]+=x*y
    return r
cand=[]; seen=set()
for x in sorted(H,key=lambda x:sum(x["crossings"])):
    k=tuple(sorted(x["D_t"].items()))
    if k in seen or len(cand)>=40: continue
    seen.add(k); A,B=knots(x); cand.append((x,A,B,ranks(A),ranks(B)))
best=None
for i,j in itertools.permutations(range(len(cand)),2):
    _,A1,B1,a1,b1=cand[i]; _,A2,B2,a2,b2=cand[j]
    for swap in (False,True):
        pa,pb=(b2,a2) if swap else (a2,b2)
        q=Q(add(mul(a1,pa),mul(b1,pb),-1))
        if min(q)<0<max(q):
            n=len(A1.crossings)+len((B2 if swap else A2).crossings)
            if best is None or n<best[0]: best=(n,i,j,swap,q)
n,i,j,swap,q=best
x1,A1,B1,*_=cand[i]; x2,A2,B2,*_=cand[j]
if swap: A2,B2=B2,A2
K=A1.connected_sum(A2); Kp=B1.connected_sum(B2)
D=add(ranks(K),ranks(Kp),-1); qd=Q(D)
print("crossings",len(K.crossings),len(Kp.crossings),"Q direct",qd,"matches formula",qd==q)
print("factor D's:",x1["D_t"],x2["D_t"],"swap",swap)
json.dump(dict(Q=qd,D={int(k):v for k,v in D.items() if v},K_pd=K.PD_code(),Kprime_pd=Kp.PD_code(),
  summand1=dict(t1=x1["t1"],t2=x1["t2"],mutation=x1["mutation"]),summand2=dict(t1=x2["t1"],t2=x2["t2"],mutation=x2["mutation"],swapped=swap)),open(HERE/'mixed_sign_Q_composite.json','w'))
