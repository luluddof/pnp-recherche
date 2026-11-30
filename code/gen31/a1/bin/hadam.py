# test: E = {(B_q(u_s,u_t))_{s<t} : q in I_Z(2)} in k^{C(k,2)}; dim of Hadamard square E∘E
import sys, random, itertools
from flint import nmod_mat
p=2**31-1; n=6; k=int(sys.argv[1]); seed=int(sys.argv[2])
rnd=random.Random(seed)
U=[[rnd.randrange(p) for _ in range(n+1)] for _ in range(k)]
M=[(i,j) for i in range(n+1) for j in range(i,n+1)]
E=nmod_mat([[u[i]*u[j]%p for (i,j) in M] for u in U],p)
Nl,w=E.nullspace()
qs=[[int(Nl[r,c]) for r in range(len(M))] for c in range(w)]
def B(q,a,b):  # polarization of q at a,b
    s=0
    for (i,j),c in zip(M,q):
        s+= c*(a[i]*b[j]+a[j]*b[i]) if i!=j else 2*c*a[i]*b[i]
    return s%p
pairs=list(itertools.combinations(range(k),2))
vecs=[[B(q,U[s],U[t]) for (s,t) in pairs] for q in qs]
print('dim E',nmod_mat(vecs,p).rank(),'of',len(pairs))
had=[[a*b%p for a,b in zip(vecs[i],vecs[j])] for i in range(w) for j in range(i,w)]
print('dim E∘E',nmod_mat(had,p).rank(),'C(k,2)=',len(pairs))
