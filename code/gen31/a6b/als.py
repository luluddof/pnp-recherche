# numeric (N): best approximation of Delta_{12|34|56} by k terms with given type counts, per-term rank-1 SVD sweeps (real).
import numpy as np, sys, itertools
T={'A':'123|456','B':'125|346','C':'134|256','D':'13|2456','E':'14|2356'}
def delta(n):
    I=np.eye(n); return np.einsum('ab,cd,ef->abcdef',I,I,I)
def blocks(s): return [tuple(int(c)-1 for c in b) for b in s.split('|')]
def term_full(K1,K2,f1,f2,n):
    t=np.outer(f1,f2).reshape([n]*6)  # axes order K1+K2
    perm=list(K1)+list(K2); inv=np.argsort(perm)
    return t.transpose(inv)
def mat(R,K1,K2,n):
    return R.transpose(list(K1)+list(K2)).reshape(n**len(K1),n**len(K2))
def run(n,types,iters=300,seed=0):
    rng=np.random.default_rng(seed); D=delta(n)
    terms=[]
    for ty in types:
        K1,K2=blocks(T[ty]); terms.append([K1,K2,rng.standard_normal(n**len(K1)),rng.standard_normal(n**len(K2))])
    full=[term_full(K1,K2,f1,f2,n) for K1,K2,f1,f2 in terms]
    S=sum(full)
    for it in range(iters):
        for i,(K1,K2,f1,f2) in enumerate(terms):
            Rt=D-(S-full[i])
            M=mat(Rt,K1,K2,n)
            # one step of power iteration + exact rank1 via svds for small sizes
            u,s,vt=np.linalg.svd(M,full_matrices=False)
            f1=u[:,0]*s[0]; f2=vt[0]
            terms[i][2]=f1; terms[i][3]=f2
            new=term_full(K1,K2,f1,f2,n); S=S-full[i]+new; full[i]=new
        if it%50==0 or it==iters-1:
            err=np.sum((D-S)**2)
    return err
if __name__=='__main__':
    n=int(sys.argv[1]); types=sys.argv[2]; iters=int(sys.argv[3]); seeds=int(sys.argv[4])
    best=min(run(n,types,iters,sd) for sd in range(seeds))
    print(n,types,'best sq residual %.6f'%best,flush=True)
