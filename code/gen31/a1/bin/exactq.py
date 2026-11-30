# Exact (over Z/Q) kernel of A(u): {c in I_2(nu_d P^n) : Q_c * nu_d(u_t) = 0, t=1..k} at an integer point configuration.
# Columns: binomial basis of I_2 (x_a x_b - x_c x_d), rows: components of 2Q p_t.  Entries are degree-d polys in u.
import sys, random, itertools
from flint import fmpz_mat, nmod_mat
def mons(n,d): return [e for e in itertools.product(range(d+1),repeat=n+1) if sum(e)==d]
def build(n,d,U):
    M=mons(n,d); N=len(M)
    groups={}
    for i in range(N):
        for j in range(i,N):
            t=tuple(x+y for x,y in zip(M[i],M[j])); groups.setdefault(t,[]).append((i,j))
    quads=[(prs[0],pr) for t,prs in sorted(groups.items()) for pr in prs[1:]]
    pts=[[ eval_m(u,m) for m in M] for u in U]
    A=[[0]*len(quads) for _ in range(len(U)*N)]
    for ci,q in enumerate(quads):
        for t,p in enumerate(pts):
            for (a,b),s in ((q[0],1),(q[1],-1)):
                if a==b: A[t*N+a][ci]+=2*s*p[a]
                else: A[t*N+a][ci]+=s*p[b]; A[t*N+b][ci]+=s*p[a]
    return A,len(quads)
def eval_m(u,m):
    v=1
    for x,e in zip(u,m): v*=x**e
    return v
if __name__=='__main__':
    n,d,k,B,seed=map(int,sys.argv[1:6])
    rnd=random.Random(seed)
    U=[[rnd.randint(1,B) for _ in range(n+1)] for _ in range(k)]
    A,D=build(n,d,U)
    Az=fmpz_mat(A)
    p=2**31-1
    rp=nmod_mat([[x%p for x in r] for r in A],p).rank()
    K,nk=Az.nullspace()
    # K columns: first nk columns span nullspace over Q (integer vectors)
    Kc=fmpz_mat([[K[i,j] for j in range(nk)] for i in range(D)])
    ok=(Az*Kc).is_zero() if nk>0 else True
    print(f"n={n} d={d} k={k} B={B} seed={seed} D={D} rank_mod_p={rp} => kernel_Q<= {D-rp}; exact Q nullspace dim={nk}, A*K==0: {ok}",flush=True)
