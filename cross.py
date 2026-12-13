from grid import r
def H(n): return sum(1/k for k in range(1,n+1))
for n in [150,500,700,723,724,725,726,800]:
    print(n, '%.3e'%(r(n)-H(n)), flush=True)
