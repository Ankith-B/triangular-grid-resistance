import numpy as np, math, pyamg
from grid import build
s=2*math.sqrt(3)/math.pi
for n in [2048,3072]:
    L,idx=build(n); a=idx[(0,0)]; b=idx[(n,0)]
    keep=np.ones(L.shape[0],bool); keep[b]=False
    Lr=L[keep][:,keep].tocsr(); ai=a if a<b else a-1
    rhs=np.zeros(Lr.shape[0]); rhs[ai]=1
    ml=pyamg.smoothed_aggregation_solver(Lr)
    v=ml.solve(rhs,tol=1e-13,accel='cg',maxiter=500)
    res=np.linalg.norm(Lr@v-rhs)
    print(n,'%.6f'%v[ai],'%.6f'%(v[ai]-s*math.log(n)),'residual %.1e'%res,flush=True)
