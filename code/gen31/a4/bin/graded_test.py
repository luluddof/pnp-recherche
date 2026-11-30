# test whether a colour matrix is graded (colour(i,j)=a_i+b_j in some elementary abelian 2-group, injective on colours)
import sys; sys.path.insert(0,'.')
from core import popc
def reduce(v,basis):
    for p in sorted(basis,reverse=True):
        if (v>>p)&1: v^=basis[p]
    return v
def is_graded(C):
    r=len(C); s=len(C[0])
    vec=lambda i,j: (1<<i)|(1<<(r+j))
    first={}; basis={}
    def add(v):
        v=reduce(v,basis)
        if v: basis[v.bit_length()-1]=v
    for i in range(r):
        for j in range(s):
            c=abs(C[i][j])
            if c in first: add(vec(i,j)^vec(*first[c]))
            else: first[c]=(i,j)
    # fully reduce basis then check distinct colours distinct mod R
    reps=set()
    for c,(i,j) in first.items():
        v=reduce(vec(i,j),basis)
        # canonical: reduce fully (basis with pivots); since basis may not be fully reduced, iterate
        reps.add(v)
    return len(reps)==len(first), len(basis)
if __name__=="__main__":
    txt=open(sys.argv[1]).read().split('\n')
    M=[list(map(int,l.split())) for l in txt if l.strip() and all(t.lstrip('-').isdigit() for t in l.split())]
    print(is_graded(M))
