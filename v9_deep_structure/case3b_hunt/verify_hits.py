import sys,json,collections
sys.path.insert(0,'/tmp/rerun'); sys.path.insert(0,'/tmp/t2'); sys.dont_write_bytecode=True
import test_possibility_b as P
from hunt_lemma_d import TanglePD,numerator_glue
from run import mult
H=[json.loads(l) for i in (0,1) for l in open(f'/tmp/t2/hits{i}.jsonl')]
uniq={}
for h in H: uniq[json.dumps([h["kind"],h["t1"][1:],h["t2"][1:]])]=h
res=collections.Counter(); bad=0; polys=collections.defaultdict(set); t2s=collections.defaultdict(set)
for h in uniq.values():
    t1=TanglePD(*h["t1"][1:]); t2=TanglePD(*h["t2"][1:])
    A=numerator_glue(t1,t2); B=numerator_glue(t1.mutate(h["kind"]),t2)
    A.simplify("global"); B.simplify("global")   # different diagrams from the first run
    a,_=P.hfk_laurent(A); b,_=P.hfk_laurent(B)
    diff={k:a.get(k,0)-b.get(k,0) for k in set(a)|set(b) if a.get(k,0)!=b.get(k,0)}
    dl=collections.Counter()
    for (al,d),v in diff.items(): dl[d]+=v
    if any(dl.values()): bad+=1
    g=h["group"]; res[g,mult(diff) if diff else "D=0 on recompute"]+=1
    if diff: polys[g].add(tuple(sorted(diff.items()))); t2s[g].add(h["t2"][0])
print("hits",len(H),"unique",len(uniq),"delta-invariance violations",bad)
for k,v in sorted(res.items(),key=str): print(k,v)
for g in polys: print(g,"distinct difference polys",len(polys[g]),"distinct T2",len(t2s[g]))
