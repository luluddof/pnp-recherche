# common singular locus of the kernel quadrics (in P(W^*)) for nu_2(P^n), k points
import sys, random, numpy as np, functools
from vk import setup, P
from flint import nmod_mat
n,k,seed=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
d=2
M,M2,pairs=setup(n,d); N=len(M)
rnd=random.Random(seed)
U=[[rnd.randrange(1,P) for _ in range(n+1)] for _ in range(k)]
ev=lambda u,m: functools.reduce(lambda a,b:a*b%P,[pow(x,e,P) for x,e in zip(u,m)],1)
E=[[ev(u,m) for m in M] for u in U]
Nl,_=nmod_mat(E,P).nullspace(); w=N-k
Q=np.array([[int(Nl[i,j]) for j in range(w)] for i in range(N)],dtype=np.int64)
iu=np.triu_indices(w)
rows=[((Q[pairs[cc][0]].T@Q[pairs[cc][1]])%P)[iu] for cc in range(len(M2))]
R=nmod_mat([[int(x) for x in r] for r in rows],P)
K,kd=R.nullspace(); print('n',n,'k',k,'kernel dim',kd)
big=[]
for t in range(kd):
    S=[[0]*w for _ in range(w)]
    for idx,(i,j) in enumerate(zip(*iu)):
        v=int(K[idx,t]); 
        if i==j: S[i][i]=2*v%P
        else: S[i][j]=v; S[j][i]=v
    big+=S
if kd:
    B=nmod_mat(big,P); print('common kernel of kernel-quadrics in W* (extra vertex dim):', w-B.rank())
