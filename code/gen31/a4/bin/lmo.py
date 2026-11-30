# reproduce LMO constructions with the explicit f_O signs (n=5) and check with verify.py
import sys; sys.path.insert(0,'.')
from core import *; from verify import verify
n=5; N=1<<n; full=N-1
e=[1<<i for i in range(n)]
H=e+[full^x for x in e]
def lmo_matrix(A,B):
    lab={z:k+1 for k,z in enumerate(sorted(set(a^b for a in A for b in B)))}
    return [[(-1)**fO(a,b,n)*lab[a^b] for b in B] for a in A]
# Thm2 k=1: B = weights 2,3 ; Thm1: B = complement of H ∪ (H+e_ij) for some pairs
B20=[x for x in range(N) if popc(x) in (2,3)]
M=lmo_matrix(H,B20); print('[10,%d,%d]'%(len(B20),len(set(a^b for a in H for b in B20))), verify(M)[:2])
# Thm1 n=5: remove H and H+e_ij for pairs in lex order
pairs=list(itertools.combinations(range(n),2))
for t in range(0,len(pairs)+1):
    rem=set(H)
    for (i,j) in pairs[:t]:
        rem|={h^e[i]^e[j] for h in H}
    B=[x for x in range(N) if x not in rem]
    if not B: break
    nn=len(set(a^b for a in H for b in B))
    ok=verify(lmo_matrix(H,B))[0]
    print('t=%d [10,%d,%d] verify=%s'%(t,len(B),nn,ok))
M16=None
