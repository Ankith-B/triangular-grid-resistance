from fractions import Fraction as F
def rex(n):
    idx={}
    for i in range(n+1):
        for j in range(n+1-i): idx[(i,j)]=len(idx)
    N=len(idx); L=[[F(0)]*N for _ in range(N)]
    for (i,j),k in idx.items():
        for di,dj in ((1,0),(0,1),(-1,1)):
            q=(i+di,j+dj)
            if q in idx:
                l=idx[q]; L[k][l]-=1;L[l][k]-=1;L[k][k]+=1;L[l][l]+=1
    b=idx[(n,0)]; a=idx[(0,0)]
    keep=[k for k in range(N) if k!=b]
    M=[[L[r][c] for c in keep]+[F(1 if r==a else 0)] for r in keep]
    m=len(M)
    for c in range(m):
        p=next(r for r in range(c,m) if M[r][c]!=0); M[c],M[p]=M[p],M[c]
        for r in range(m):
            if r!=c and M[r][c]!=0:
                f=M[r][c]/M[c][c]; M[r]=[x-f*y for x,y in zip(M[r],M[c])]
    ai=keep.index(a); return M[ai][m]/M[ai][ai]
for n in range(1,9): print(n, rex(n))
