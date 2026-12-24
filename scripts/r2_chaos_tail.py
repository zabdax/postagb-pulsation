"""Fraction of R Sct-like signals on a star's own cadence with T no larger than observed.
usage: python scripts/r2_chaos_tail.py <canon> <observed T>"""
import sys; sys.path.insert(0,'scripts')
import numpy as np, r2_chaos as C, json
c=sys.argv[1]; T0=float(sys.argv[2]); rng=np.random.default_rng(5); t,y,e,p=C.star_series(c); t,y,e=C.bin_series(t,y,e,p/16); th,_=C.fit_sho(t,y,e,p)
v=[]
for _ in range(150):
    a=C.chaotic("rsct",t,e,th,rng); v.append(C.statistic(*a,C.fit_sho(*a,th[1])[0])[0])
v=np.array(v); print(c,"T check",round(C.statistic(t,y,e,th)[0],2),"frac of R Sct sims with T <= observed: %.3f"%(v<=T0).mean(),"n",len(v))
