import sys,time,itertools
sys.dont_write_bytecode=True
from sat_f2 import solve
t0=time.time(); sat=[]
for ms in itertools.combinations_with_replacement(range(5),4):
    r=solve(5,ms); print(ms,r,'%.0fs'%(time.time()-t0),flush=True)
    if r: sat.append(ms)
print('n=5 k=4 SAT multisets:',sat)
