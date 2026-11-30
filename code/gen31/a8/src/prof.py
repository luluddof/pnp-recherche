import sys,time; sys.path.insert(0,'.')
exec(open('test28.py').read().split("p,c=optimize_window")[0])
t=time.time(); print('cost unperm',window_cost(S,n), time.time()-t)
t=time.time(); p,c=optimize_window(S,n,iters=1); print('opt',c,time.time()-t,flush=True)
S2=permute_set(S,p,n)
a,b=ctz_clo(S2,n); w=n-a-b; import numpy as np
print('unsorted',(w>0).sum(),'mean w',w[w>0].mean(),'max',w.max())
t=time.time(); E=Enc(n,7); print('base clauses',len(E.cl),time.time()-t)
t=time.time(); tot=0
for x in S2[w>0][:200]: tot+=len(E.add_output(int(x)))
print('200 outputs clauses',tot,time.time()-t)
