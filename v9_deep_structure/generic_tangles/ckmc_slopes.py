import json
from common import *
from slopes import measure
from fix_slopes import fix
C=from_kht(T_CKMC_WORD,1); out={}
for k in range(4):
    T=C.rotate_ccw(k); m=T.matching()[0]
    for cm,dm in ((3,7),(5,9),(7,11)):
        sl,res,nd,rk,nc=measure(T,cm,dm)
        print(k,m,cm,sl,"res",res,"data",nd,"rank",rk,nc,flush=True)
        if res<1e-6 and rk==nc: break
    s,ok=fix(sl,m); out[k]=dict(matching=m,slopes=s,exact=bool(res<1e-6 and rk==nc),consistent=ok)
    json.dump(out,open(HERE/'ckmc_slopes.json','w'),indent=1)
print(out)
