# quadratic persistence of Segre P^{m-1} x P^{n-1} via random points, exact mod prime
import random, itertools, sys
P=1000003
def rank_mod(rows):
    rows=[r[:] for r in rows]; rk=0; ncol=len(rows[0]) if rows else 0
    for c in range(ncol):
        piv=None
        for i in range(rk,len(rows)):
            if rows[i][c]%P: piv=i;break
        if piv is None: continue
        rows[rk],rows[piv]=rows[piv],rows[rk]
        inv=pow(rows[rk][c],P-2,P)
        rows[rk]=[x*inv%P for x in rows[rk]]
        for i in range(len(rows)):
            if i!=rk and rows[i][c]%P:
                f=rows[i][c]; rows[i]=[(x-f*y)%P for x,y in zip(rows[i],rows[rk])]
        rk+=1
    return rk
def qp(m,n,seed=1):
    random.seed(seed)
    N=m*n; idx=lambda i,j:i*n+j
    minors=list(itertools.product(itertools.combinations(range(m),2),itertools.combinations(range(n),2)))
    D=len(minors)
    # Q_minor as symmetric matrix: q = x_ij x_kl - x_il x_kj ; Q[a][b] coefficient/2 symmetric; use 2Q
    def Qp(minor,p):  # (2Q) p vector
        (i,k),(j,l)=minor; v=[0]*N
        for (a,b,s) in [(idx(i,j),idx(k,l),1),(idx(i,l),idx(k,j),-1)]:
            v[a]=(v[a]+s*p[b])%P; v[b]=(v[b]+s*p[a])%P
        return v
    for k in range(0,N):
        pts=[]
        for t in range(k):
            a=[random.randrange(P) for _ in range(m)]; b=[random.randrange(P) for _ in range(n)]
            pts.append([a[i]*b[j]%P for i in range(m) for j in range(n)])
        # linear map c in F^D -> concat_t sum_c c_minor * (2Q_minor p_t); kernel dim = D - rank
        cols=[]
        for mi in minors:
            col=[]
            for p in pts: col+=Qp(mi,p)
            cols.append(col)
        if k==0: rk=0
        else:
            rows=[list(r) for r in zip(*cols)]
            rk=rank_mod(rows)
        if D-rk==0: return k
    return None
for m,n in [(2,3),(3,3),(4,3),(4,4),(5,3),(5,4),(5,5),(6,4)]:
    k=qp(m,n); N=m*n
    print((m,n),'qp=',k,'codim=',(m-1)*(n-1),'py>= n+1-qp =',N-k, ' (m-1)(n-1)+2=',(m-1)*(n-1)+2, flush=True)
