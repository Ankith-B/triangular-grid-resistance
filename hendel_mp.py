import mpmath as mp, math, sys
sys.path.insert(0,'.')
import hendel  # prints its own checks on import
mp.mp.dps=30
for n in [80,160]:
    x,_=hendel.run(n, mp.mpf(1)); print(n, mp.nstr(x-mp.sqrt(3)/mp.pi,8), flush=True)
