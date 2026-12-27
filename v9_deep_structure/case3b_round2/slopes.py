"""Slopes and weights of the curves in HFT(T), measured from knot closures N(Q_s + T).
Model (s=a/b not a curve slope):  2*rank HFK(N(Q_s+T)) = sum_sigma w_sigma * |a*q + b*p|,  sigma=p/q.
A curve of T1 and one of T2 are parallel in numerator_glue(T1,T2) when sigma1 = -sigma2."""
import sys,json
from fractions import Fraction
from math import gcd
from pathlib import Path
import numpy as np
from scipy.optimize import nnls
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'lemma_d_hunt')); sys.dont_write_bytecode=True
from hunt_lemma_d import TanglePD,pretzel_tangle,hsum,vsum,vtwist,numerator_glue
def Q(a,b):                       # rational tangle of slope a/b (a,b != 0)
    x=Fraction(a,b); e=1 if x>0 else -1
    if abs(x)==1: return vtwist(e)
    if abs(x)>1: y=x-e; return hsum(Q(y.numerator,y.denominator),vtwist(e))
    y=x/(1-e*x); return vsum(Q(y.numerator,y.denominator),vtwist(e))
def rank(L):
    L.simplify("global"); return int(L.knot_floer_homology()["total_rank"])
def slopes_list(n): return [(p,q) for q in range(1,n+1) for p in range(-n,n+1) if gcd(p,q)==1]+[(1,0)]
def measure(T,cand_max=3,data_max=8):
    cand=slopes_list(cand_max); rows=[]; F=[]
    for a,b in slopes_list(data_max):
        if (a,b) in cand or a==0 or b==0: continue
        L=numerator_glue(Q(a,b),T)
        if len(L.link_components)!=1: continue
        rows.append([abs(a*q+b*p) for p,q in cand]); F.append(2*rank(L))
    M=np.array(rows,float); F=np.array(F,float)
    w,res=nnls(M,F,maxiter=2000)
    return {f"{p}/{q}":round(float(v),3) for (p,q),v in zip(cand,w) if v>1e-6}, float(res), len(F), int(np.linalg.matrix_rank(M)), len(cand)
if __name__=="__main__":
    # calibration 1: rational + rational must give a 2-bridge knot of determinant |ad+bc|
    bad=n=0
    for a,b in slopes_list(4):
        for c,d in slopes_list(4):
            if 0 in (a,b,c,d): continue
            L=numerator_glue(Q(a,b),Q(c,d))
            if len(L.link_components)!=1: continue
            n+=1; bad+=rank(L)!=abs(a*d+b*c)
    print("calibration rational+rational:",n,"knots,",bad,"mismatches")
    for nm,T in [("Q(2/3)",Q(2,3)),("P(2,-3)",pretzel_tangle(2,-3)),("P(2,-5)",pretzel_tangle(2,-5)),("P(4,-3)",pretzel_tangle(4,-3))]:
        print(nm,T.matching(),"slopes %s residual %.3g data %d rank %d/%d"%measure(T))
    S=json.load(open(HERE/'smallest_vd.json'))
    for i,x in enumerate(S,1):
        for k in ("t1","t2"):
            T=TanglePD(x[k]["pd"],x[k]["boundary"])
            sl,res,nd,rk,nc=measure(T)
            x[k]["slopes"]=dict(weights=sl,residual=res,data_points=nd)
            print(i,k,x[k]["matching"],sl,"res %.3g data %d rank %d/%d"%(res,nd,rk,nc))
    json.dump(S,open(HERE/'smallest_vd.json','w'),indent=1)
