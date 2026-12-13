import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl
from fractions import Fraction
import math, sys
def build(n, half=False):
    idx={}
    for i in range(n+1):
        for j in range(n+1-i): idx[(i,j)]=len(idx)
    rows=[];cols=[];vals=[]
    for (i,j),k in idx.items():
        for di,dj in ((1,0),(0,1),(-1,1)):
            q=(i+di,j+dj)
            if q in idx:
                c=1.0
                if half:
                    a,b=(i,j),q
                    if (a[0]==0 and b[0]==0) or (a[1]==0 and b[1]==0) or (sum(a)==n and sum(b)==n): c=0.5
                l=idx[q]; rows+= [k,l,k,l]; cols+=[l,k,k,l]; vals+=[-c,-c,c,c]
    L=sp.csr_matrix((vals,(rows,cols)),shape=(len(idx),)*2)
    return L,idx
def r(n,half=False):
    L,idx=build(n,half); a=idx[(0,0)]; b=idx[(n,0)]
    keep=[k for k in range(L.shape[0]) if k!=b]
    Lr=L[keep][:,keep].tocsc()
    rhs=np.zeros(len(keep)); ai=keep.index(a) if a<b else a; rhs[ai]=1
    v=spl.spsolve(Lr,rhs); return v[ai]
