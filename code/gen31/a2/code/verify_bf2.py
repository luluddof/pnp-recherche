import sys, itertools, time
from check import valid, contains, AP_edges
from cycfam2 import guessMC
from reflall import wordR
def col_of(w,m):
    n=len(w); return {(i,j):(0 if (w[i]-w[j])%m in (0,1,m-1) else 1) for i,j in itertools.combinations(range(n),2)}, n
for (a,b) in [(5,9),(6,8),(7,7),(8,6),(8,7),(9,5),(9,6),(10,5),(6,9),(10,4)]:
    t0=time.time()
    w,m=guessMC(a,b); col,n=col_of(w,m); r1=valid(col,n,('MC',a),b)
    print('a=%d b=%d ordered n=%d -> R_ord(MC_a,AP_b) >= %d : %s (%.1fs)'%(a,b,n,n+1,r1,time.time()-t0),flush=True)
