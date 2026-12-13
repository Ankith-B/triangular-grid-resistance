# Delta-Y reduction T_k -> T_{k-1}, edges stored as resistances
from fractions import Fraction as Fr
import math, sys
def reduce_once(k, R):
    # R: dict frozenset({p,q}) -> resistance, vertices (i,j), i+j<=k
    def r(p,q): return R[frozenset((p,q))]
    legs={}  # (vertex, center) -> leg resistance
    for i in range(k):
        for j in range(k-i):
            A,B,C=(i,j),(i+1,j),(i,j+1)
            ab,bc,ca=r(A,B),r(B,C),r(C,A); s=ab+bc+ca
            c=(i,j)  # center index -> becomes vertex (i,j) of T_{k-1}
            legs[(A,c)]=ab*ca/s; legs[(B,c)]=ab*bc/s; legs[(C,c)]=bc*ca/s
    by_v={}
    for (v,c),x in legs.items(): by_v.setdefault(v,[]).append((c,x))
    newR={}; tails={}
    def add(p,q,x):
        key=frozenset((p,q))
        newR[key]= x if key not in newR else 1/(1/newR[key]+1/x)
    for v,lst in by_v.items():
        if len(lst)==1: tails[v]=lst[0][1]
        elif len(lst)==2: (c1,x1),(c2,x2)=lst; add(c1,c2,x1+x2)
        else:
            (c1,x1),(c2,x2),(c3,x3)=lst; P=x1*x2+x2*x3+x3*x1
            add(c1,c2,P/x3); add(c2,c3,P/x1); add(c1,c3,P/x2)
    return newR, tails
def run(n, one=1):
    R={}
    for i in range(n+1):
        for j in range(n+1-i):
            for di,dj in ((1,0),(0,1),(-1,1)):
                q=(i+di,j+dj)
                if q[0]>=0 and q[0]+q[1]<=n: R[frozenset(((i,j),q))]=one
    k=n; tail_a=0
    while k>1:
        R,t=reduce_once(k,R); tail_a+=t[(0,0)]; k-=1
    x=R[frozenset(((0,0),(1,0)))]
    tail_a+=x/3
    return x, 2*tail_a
x6,r6=run(6,Fr(1)); print("x6/3 =",x6/3, " r6 =",r6)
s3=math.sqrt(3)/math.pi
for n in [10,20,40,80,160]:
    x,_=run(n,1.0); print(n, "%.3e"%(x-s3))
x,_=run(150,1.0); print("t1(150,1)=%.9f"%(x/3), "1/(pi sqrt3)=%.9f"%(1/(math.pi*math.sqrt(3))))
