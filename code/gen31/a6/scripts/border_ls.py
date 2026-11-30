# Numerical (N): best approximation of Delta_P by k R-terms (real LS, random restarts); tiny residual suggests border rank <= k.
import sys, itertools, numpy as np
from scipy.optimize import least_squares
def parse(s): return [tuple(int(c)-1 for c in b) for b in s.split('|')]
Ps=sys.argv[1]; Rs=sys.argv[2].split(','); n=int(sys.argv[3]); k=int(sys.argv[4]); restarts=int(sys.argv[5])
P=parse(Ps); R=[parse(q) for q in Rs]; d=sum(len(b) for b in P)
T=np.ones((n,)*d)
idx=np.indices((n,)*d)
for b in P:
    for j in b[1:]: T=T*(idx[b[0]]==idx[j])
letters='abcdefghij'
def term(Q,params):
    # params: list of arrays for blocks
    ins=[]; outs=''.join(letters[:d])
    for b,a in zip(Q,params): ins.append(''.join(letters[j] for j in b))
    return np.einsum(','.join(ins)+'->'+outs,*params)
best_overall=[]
rng=np.random.default_rng(0)
for types in itertools.combinations_with_replacement(range(len(R)),k):
    shapes=[[(n,)*len(b) for b in R[t]] for t in types]
    sizes=[[int(np.prod(s)) for s in sh] for sh in shapes]
    tot=sum(sum(s) for s in sizes)
    def unpack(x):
        out=[];p=0
        for sh,sz in zip(shapes,sizes):
            ps=[]
            for s,z in zip(sh,sz): ps.append(x[p:p+z].reshape(s)); p+=z
            out.append(ps)
        return out
    def res(x):
        A=np.zeros_like(T)
        for t,ps in zip(types,unpack(x)): A=A+term(R[t],ps)
        return (A-T).ravel()
    best=1e9
    for r in range(restarts):
        x0=rng.normal(size=tot)
        sol=least_squares(res,x0,max_nfev=3000,xtol=1e-14,ftol=1e-14,gtol=1e-14)
        v=np.sum(sol.fun**2); best=min(best,v)
    best_overall.append((best,[Rs[t] for t in types]))
best_overall.sort()
for b,t in best_overall[:5]: print('%.3e'%b,t)
