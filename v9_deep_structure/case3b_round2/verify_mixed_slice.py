import json,collections,sys
sys.dont_write_bytecode=True
from slopes import TanglePD,numerator_glue,HERE
from falsify_single import analyse
import test_possibility_b as P
H=[json.loads(l) for i in (0,1) for l in open(HERE/f'single_hits{i}.jsonl')]
for n,x in enumerate(H):
    t1=TanglePD(x["t1"]["pd"],x["t1"]["boundary"]); t2=TanglePD(x["t2"]["pd"],x["t2"]["boundary"])
    A=numerator_glue(t1,t2); B=numerator_glue(t1.mutate(x["mutation"]),t2)
    A.backtrack(30); B.backtrack(30); A.simplify("global"); B.simplify("global")
    a,_=P.hfk_laurent(A); b,_=P.hfk_laurent(B)
    per=collections.defaultdict(collections.Counter); tot=collections.Counter()
    for q in set(a)|set(b):
        v=a.get(q,0)-b.get(q,0)
        if v: per[q[1]][q[0]]+=v; tot[q[0]]+=v
    print(n,"crossings",len(A.crossings),len(B.crossings),"mutation",x["mutation"],x["t1"]["name"],"|",x["t2"]["name"])
    for d in sorted(per): 
        r=analyse(per[d]); print("  delta",d,"sum",sum(per[d].values()),"mult",r[0],"Q_d",r[1])
    print("  total",analyse(tot))
    E1,E2=A.exterior(),B.exterior()
    print("  volumes",E1.volume(),E2.volume(),E1.solution_type(),"isometric",E1.is_isometric_to(E2))
    x.update(closure_before_pd=A.PD_code(min_strand_index=1),closure_after_pd=B.PD_code(min_strand_index=1))
json.dump(H,open(HERE/'mixed_slice_single_mutation.json','w'),indent=1)
