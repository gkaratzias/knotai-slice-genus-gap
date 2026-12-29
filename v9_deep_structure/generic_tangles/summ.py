import json,collections
from common import HERE
c=collections.Counter(); R=[]
for w in (0,1):
    c.update(json.load(open(HERE/f'targeted{w}_stats.json'))); R+=[json.loads(l) for l in open(HERE/f'targeted{w}_rows.jsonl')]
print({k:v for k,v in c.items() if not k.startswith(("tried","hit"))})
fam=collections.Counter(); 
for k,v in c.items():
    if k.startswith("tried"): fam[k[6:]]=(v,c.get("hit"+k[5:],0))
for k,(v,h) in sorted(fam.items(),key=lambda x:-x[1][1])[:10]: print(f"{k}: {h}/{v}")
print("nonzero",len(R),"mult",collections.Counter(r["mult"] for r in R),"distinct Q",len({tuple(map(abs,r["Q"])) for r in R if r["Q"]}),"distinct T1 with hit",len({r["t1"]["name"] for r in R}))
