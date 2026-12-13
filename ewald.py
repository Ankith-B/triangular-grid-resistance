import mpmath as mp
mp.mp.dps=25
def lat(b1,b2,R):
    pts=[]
    for i in range(-R,R+1):
        for j in range(-R,R+1): pts.append((i*b1[0]+j*b2[0], i*b1[1]+j*b2[1]))
    return pts
def dual(b1,b2):
    d=b1[0]*b2[1]-b1[1]*b2[0]
    return (b2[1]/d,-b2[0]/d),(-b1[1]/d,b1[0]/d), abs(d)
def G(b1,b2,x,t0=mp.mpf('0.05'),R=12):
    d1,d2,A=dual(b1,b2)
    recip=mp.mpf(0)
    for (a,b) in lat(d1,d2,R):
        if a==0 and b==0: continue
        k2=a*a+b*b; recip+=mp.cos(2*mp.pi*(a*x[0]+b*x[1]))*mp.e**(-4*mp.pi**2*k2*t0)/(4*mp.pi**2*k2)
    real=mp.mpf(0); H=None
    for (a,b) in lat(b1,b2,R):
        r2=(x[0]+a)**2+(x[1]+b)**2
        if r2==0: continue
        real+=mp.e1(r2/(4*t0))/(4*mp.pi)
    return recip/A+real-t0/A, A
s3=mp.sqrt(3)
e1=(mp.mpf(1),mp.mpf(0)); e2=(mp.mpf(1)/2,s3/2)
L0b1=(e1[0]+e2[0],e1[1]+e2[1]); L0b2=(2*e2[0]-e1[0],2*e2[1]-e1[1])
g,_=G(L0b1,L0b2,e1); print("G_L0(e1) =",g,"  -log3/(8pi) =",-mp.log(3)/(8*mp.pi))
# Robin mass of Lambda: x=0, exclude nu=0 term and add its regular part
t0=mp.mpf('0.05'); g0,A=G(e1,e2,(0,0),t0)
H=g0+(-mp.euler+mp.log(4*t0))/(4*mp.pi)
tau=mp.exp(1j*mp.pi/3); q=mp.exp(2j*mp.pi*tau)
eta=mp.exp(1j*mp.pi*tau/12)*mp.nprod(lambda n:1-q**n,[1,mp.inf])
print("H_Lambda(0) =",H,"  formula =",-mp.log(2*mp.pi*abs(eta)**2)/(2*mp.pi))
