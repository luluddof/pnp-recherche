# qp of Segre via random points, flint nmod_mat; binary search on k
import random, itertools, sys
from flint import nmod_mat
P=2**31-1
def kernel_dim(m,n,k,seed):
    rnd=random.Random(seed); N=m*n; idx=lambda i,j:i*n+j
    minors=list(itertools.product(itertools.combinations(range(m),2),itertools.combinations(range(n),2)))
    D=len(minors)
    if k==0: return D
    pts=[]
    for t in range(k):
        a=[rnd.randrange(P) for _ in range(m)]; b=[rnd.randrange(P) for _ in range(n)]
        pts.append([a[i]*b[j]%P for i in range(m) for j in range(n)])
    M=nmod_mat(k*N,D,P)
    for c,((i,kk),(j,l)) in enumerate(minors):
        for t,p in enumerate(pts):
            base=t*N
            for (a,b,s) in [(idx(i,j),idx(kk,l),1),(idx(i,l),idx(kk,j),-1)]:
                M[base+a,c]=(int(M[base+a,c])+s*p[b])%P
                M[base+b,c]=(int(M[base+b,c])+s*p[a])%P
    return D-M.rank()
def qp(m,n,seed=7):
    lo,hi=0,(m-1)*(n-1)   # qp<=codim
    while lo<hi:
        mid=(lo+hi)//2
        if kernel_dim(m,n,mid,seed)==0: hi=mid
        else: lo=mid+1
    return lo
for m,n in [(int(a),int(b)) for a,b in (x.split(',') for x in sys.argv[1:])]:
    k=qp(m,n); k2=qp(m,n,seed=99)
    print((m,n),'qp=',k,k2,'BSR>= mn-qp =',m*n-k,'upper mn-3 =',m*n-3,flush=True)
