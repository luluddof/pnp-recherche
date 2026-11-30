import itertools, time, math
from check import valid, contains, AP_edges
from reflall import wordR
def col_of(w,m):
    n=len(w); return {(i,j):(0 if (w[i]-w[j])%m in (0,1,m-1) else 1) for i,j in itertools.combinations(range(n),2)}, n
# (MC size a, AP size b) ; paper Table 8 indexes (AP=b, MC=a)
for (a,b) in [(15,3),(16,3),(11,4),(9,5),(8,6),(6,8),(4,9),(5,9)]:
    t0=time.time(); w,m=wordR(a,b); col,n=col_of(w,m)
    r=valid(col,n,('MC',a),b)
    rev={(i,j):col[(n-1-j,n-1-i)] for (i,j) in col}; rr=contains(rev,n,AP_edges(b),b,0)
    print('R_ref(AP_%d, MC_%d) >= %d [conj floor=%d]: n=%d, red MC/blue AP check %s, blue reversed AP present %s (%.1fs)'%(b,a,n+1,math.floor((b-1)*(a-0.5)),n,r,rr,time.time()-t0),flush=True)
