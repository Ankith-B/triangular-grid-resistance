import numpy as np, math, mpmath as mp
from grid import r
s=2*math.sqrt(3)/math.pi
mp.mp.dps=30
cp = (2*mp.sqrt(3)/mp.pi)*(mp.euler+mp.log(12*mp.pi/mp.gamma(mp.mpf(1)/3)**3))
print("c' =",cp)
# eta check (10)
tau=mp.exp(1j*mp.pi/3); q=mp.exp(2j*mp.pi*tau)
eta=mp.exp(1j*mp.pi*tau/12)*mp.nprod(lambda n:1-q**n,[1,mp.inf])
print("|eta|^2", abs(eta)**2, mp.mpf(3)**0.25*mp.gamma(mp.mpf(1)/3)**3/(4*mp.pi**2))
# formula (3): theta = (2pi/m) xi, xi in Lambda0^*; parametrize characters of Lambda/mLambda0 via (alpha,beta)=(theta.e1,theta.e2)
# chi(i e1 + j e2)=exp(i(i alpha + j beta)); trivial on m(e1+e2), m(2e2-e1): m(alpha+beta), m(2beta-alpha) in 2piZ
def rp(m):
    tot=0.0
    # alpha+beta = 2pi a/m, 2beta-alpha = 2pi b/m  -> beta=2pi(a+b)/(3m), alpha=2pi(2a-b)/(3m), a,b mod ... enumerate lattice mod 2pi Z^2
    seen=set()
    for a in range(3*m):
        for b in range(3*m):
            al=(2*a-b)%(3*m); be=(a+b)%(3*m)
            if (al,be) in seen: continue
            seen.add((al,be))
    assert len(seen)==3*m*m
    for al,be in seen:
        if al==0 and be==0: continue
        A=2*math.pi*al/(3*m); Bt=2*math.pi*be/(3*m)
        lam=6-2*math.cos(A)-2*math.cos(Bt)-2*math.cos(Bt-A)
        tot+=(1-math.cos(m*A))/lam
    return 4/m**2*tot
for m in [1,2,3,5,10]:
    print(m, rp(m), r(m,half=True))
for m in [32,64,128,256]:
    print(m, rp(m)-s*math.log(m)-float(cp))
# Lemma 13 m=1,2
def Rinf(m):
    h=lambda u: (1/mp.sin(u))*(1/mp.sqrt(3+mp.sin(u)**2)-1/mp.sqrt(3))
    return 2/(mp.pi*mp.sqrt(3))*sum(mp.mpf(1)/(2*k-1) for k in range(1,m+1))+2/mp.pi*mp.quad(lambda u: mp.sin(m*u)**2*h(u),[0,mp.pi/2])
print(Rinf(1), Rinf(2), mp.mpf(8)/3-4*mp.sqrt(3)/mp.pi)
for m in [10,20,40]:
    print(m, Rinf(m)-(mp.log(m)+mp.euler+mp.log(2*mp.sqrt(3)))/(mp.pi*mp.sqrt(3)))
