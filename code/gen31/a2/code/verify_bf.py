# brute-force (backtracking embedding, check.py) verification of ordered and reflective families
import sys, itertools, time
from check import valid, contains, AP_edges
from cycfam2 import guessMC
from reflall import wordR
def col_of(w,m):
    n=len(w); return {(i,j):(0 if (w[i]-w[j])%m in (0,1,m-1) else 1) for i,j in itertools.combinations(range(n),2)}, n
A=int(sys.argv[1]); B=int(sys.argv[2])
for a in range(3,A+1):
  if True:
    pass
  for _ in [0]:
    for b in range(3,B+1):
        t0=time.time()
        w,m=guessMC(a,b); col,n=col_of(w,m); r1=valid(col,n,('MC',a),b)
        w2,m2=wordR(a,b); col2,n2=col_of(w2,m2); r2=valid(col2,n2,('MC',a),b)
        rev={(i,j):col2[(n2-1-j,n2-1-i)] for (i,j) in col2}; r3=contains(rev,n2,AP_edges(b),b,0)
        print('a=%d b=%d ordered n=%d %s | reflective n=%d %s, reversed-AP present: %s  (%.1fs)'%(a,b,n,r1,n2,r2,r3,time.time()-t0),flush=True)
