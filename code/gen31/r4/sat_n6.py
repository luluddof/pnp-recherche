import sys,time
sys.dont_write_bytecode=True
from sat_f2 import solve
t0=time.time(); print('n=6 types (A,B,C,D,E):', solve(6,(0,1,2,3,4)), '%.1fs'%(time.time()-t0),flush=True)
