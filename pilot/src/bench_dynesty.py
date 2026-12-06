import importlib.util, os, time, numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
def mod(n):
    sp = importlib.util.spec_from_file_location(n[:-3], os.path.join(ROOT, "src", n))
    m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
sm = mod("00b_gate1b_smoke.py"); un = mod("00c_gate1c_unittest.py")
st = sm.load_hrivnak("IRAS22223+4327")
t = np.concatenate([s[0] for s in st]); y = np.concatenate([s[1] for s in st])
e = np.full(len(t), 0.015); b = np.concatenate([s[3] for s in st])
t, y, e, b = sm.clean(t, y, e, b)
P = sm.gls_period(st[0][0], st[0][1], 87.0); lo, hi = 0.75*P, 1.25*P
bands = sorted(set(b)); rng = np.random.default_rng(3)
yi = un.make_data("M1", t, e, rng, A=0.15, P1=P, P2=P*1.05)
p1h, p2h = un.find_two_periods(t, yi, e, lo, hi)
a1, b1 = max(lo,0.97*p1h), min(hi,1.03*p1h); a2,b2 = max(lo,0.97*p2h), min(hi,1.03*p2h)
if b2<=a2: a2,b2=max(lo,0.95*p2h),min(hi,1.05*p2h)
def pm(u):
    q=np.empty(3); q[0]=a1+(b1-a1)*u[0]; q[1]=a2+(b2-a2)*u[1]
    q[2]=np.log(1e-3)+(np.log(.2)-np.log(1e-3))*u[2]; return q
for nl, mc in [(200,200000),(100,60000),(50,30000)]:
    for label, ll, pr, nd in [("M1", lambda p: sm.loglike_M(p,t,yi,e,b,[p[0],p[1]],bands), pm, 3)]:
        t0=time.time()
        try:
            z,ess,nc = un.dynesty_fit2(ll,pr,nd,dlogz=0.5,nlive=nl,maxcall=mc)
            print("nlive",nl,"maxcall",mc,"sec",round(time.time()-t0,1),"ESS",round(ess),"ncall",nc,"lnZ",round(z,1),flush=True)
        except Exception as ex: print("nlive",nl,"FAIL",str(ex)[:80],flush=True)
