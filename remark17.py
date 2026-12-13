# Remark 17: evaluate formula (3) in extended precision (numpy longdouble) for m=32..512
# and Richardson-extrapolate r'_m - s log m, assuming error ~ m^-4 (then m^-6).
import numpy as np, mpmath as mp
LD=np.longdouble
pi=LD(mp.nstr(mp.pi,25)); s=2*np.sqrt(LD(3))/pi
def rp(m):
    a=np.arange(3*m,dtype=np.int64)
    A,B=np.meshgrid(a,a,indexing='ij')
    al=((2*A-B)%(3*m)).ravel(); be=((A+B)%(3*m)).ravel()
    key=np.unique(al*(3*m)+be); al=key//(3*m); be=key%(3*m)
    assert len(key)==3*m*m
    al=al[1:]; be=be[1:]   # drop theta=0 (key 0 sorts first)
    x=2*pi*al.astype(LD)/(3*m); y=2*pi*be.astype(LD)/(3*m)
    lam=6-2*np.cos(x)-2*np.cos(y)-2*np.cos(y-x)
    return 4/LD(m*m)*np.sum((1-np.cos(m*x))/lam)
ms=[32,64,128,256,512]
d=[rp(m)-s*np.log(LD(m)) for m in ms]
for m,v in zip(ms,d): print(m, '%.18f'%v)
r1=[(16*d[i+1]-d[i])/15 for i in range(len(d)-1)]
r2=[(64*r1[i+1]-r1[i])/63 for i in range(len(r1)-1)]
mp.mp.dps=25
cp=(2*mp.sqrt(3)/mp.pi)*(mp.euler+mp.log(12*mp.pi/mp.gamma(mp.mpf(1)/3)**3))
print('extrapolated %.17f'%r2[-1], ' closed form', mp.nstr(cp,18))
