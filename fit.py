import numpy as np, math, json
from grid import r
s=2*math.sqrt(3)/math.pi
ns=[128,160,192,224,256,320,384,448,512,640,768,896,1024]
rs={n:r(n) for n in ns}
json.dump(rs,open('rvals.json','w'))
def fit(cols,y,sel):
    A=np.vstack([c[sel] for c in cols]).T; return np.linalg.lstsq(A,y[sel],rcond=None)[0]
N=np.array(ns,float); R=np.array([rs[n] for n in ns]); one=np.ones_like(N)
allsel=N>=128; s256=N>=256
y=R-s*np.log(N)
res={}
res['free b,c,c1,c2 n>=128']=fit([np.log(N),one,1/N,1/N**2],R,allsel)
res['b=s: c,c1,c2 n>=128']=fit([one,1/N,1/N**2],y,allsel)
res['b=s: c,c1,c2 n>=256']=fit([one,1/N,1/N**2],y,s256)
res['b=s: c,c1,c2,c3 n>=128']=fit([one,1/N,1/N**2,1/N**3],y,allsel)
res['s log(n+1): c,c2 n>=128']=fit([one,1/N**2],R-s*np.log(N+1),allsel)
for k,v in res.items(): print(k, ' '.join('%.8f'%x for x in v))
