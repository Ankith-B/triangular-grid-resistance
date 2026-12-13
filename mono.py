from grid import r
H=0.0; prev=None; bad=[]; first_pos=None
for n in range(1,801):
    H+=1/n; d=r(n)-H
    if prev is not None and n>=5 and d<=prev: bad.append(n)
    if d>0 and first_pos is None: first_pos=n
    prev=d
print("non-increasing at:",bad[:20], "first positive:",first_pos, flush=True)
