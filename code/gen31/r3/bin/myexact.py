# Independent exact-Q check: dim of span{q_i q_j} in S_4 for q_i a Q-basis of I_Z(2), Z = k random integer points in P^n.
import sys, random, itertools
from flint import fmpz_mat, fmpq_mat
n,k,B,seed=map(int,sys.argv[1:5]); nv=n+1
rnd=random.Random(seed)
def mons(d): return [m for m in itertools.product(range(d+1),repeat=nv) if sum(m)==d]
M2=mons(2); M4=mons(4); i4={m:i for i,m in enumerate(M4)}
U=[[rnd.randint(-B,B) for _ in range(nv)] for _ in range(k)]
def ev(u,m):
    r=1
    for x,e in zip(u,m): r*=x**e
    return r
E=fmpz_mat([[ev(u,m) for m in M2] for u in U])
assert E.rank()==k
K,nk=E.nullspace()
W=[[int(K[i,j]) for i in range(len(M2))] for j in range(nk)]
w=len(W); print('dim I_Z(2)=',w)
# sanity: each basis element vanishes at points
assert all(sum(c*ev(u,m) for c,m in zip(q,M2))==0 for q in W for u in U)
cols=[]
for a in range(w):
    for b in range(a,w):
        v=[0]*len(M4)
        for c1,m1 in zip(W[a],M2):
            if c1==0: continue
            for c2,m2 in zip(W[b],M2):
                if c2: v[i4[tuple(x+y for x,y in zip(m1,m2))]]+=c1*c2
        cols.append(v)
A=fmpz_mat(cols)  # rows = products
r=A.rank()
print(f'n={n} k={k} seed={seed}: #pairs={len(cols)} rank over Q={r} kernel={len(cols)-r} h_4(I^2)={len(M4)-r}')
