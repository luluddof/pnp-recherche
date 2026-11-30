# C5 blow-up with arbitrary vertex order: vertex v in class w[v] in Z5; red iff classes differ by +-1 mod 5.
import sys; from ram import *; from check import valid
from pysat.card import CardEnc, EncType
b=int(sys.argv[1]); n=int(sys.argv[2]); K=int(sys.argv[3]) if len(sys.argv)>3 else n
m=int(sys.argv[4]) if len(sys.argv)>4 else 5   # C_m blow-up (m odd)
e=Enc(n); add_blue_AP(e,b)
c=[[e.new() for k in range(m)] for v in range(n)]
for v in range(n):
    e.cls.append(c[v]); 
    for k1 in range(m):
        for k2 in range(k1+1,m): e.cls.append([-c[v][k1],-c[v][k2]])
for i in range(n):
    for j in range(i+1,n):
        x=e.X(i,j)
        for k1 in range(m):
            for k2 in range(m):
                adj = (k1-k2)%m in (1,m-1)
                e.cls.append([-c[i][k1],-c[j][k2], x if adj else -x])
e.cls.append([c[0][0]])
# runs: same[v]: w[v]==w[v+1]
same=[e.new() for v in range(n-1)]
for v in range(n-1):
    for k in range(m): e.cls.append([-same[v],-c[v][k],c[v+1][k]])
card=CardEnc.atmost(lits=[-s for s in same],bound=K-1,top_id=e.nv,encoding=EncType.seqcounter)
with Solver(name='cadical195',bootstrap_with=e.cls+card.clauses) as s:
    r=s.solve(); print(b,n,'C%d-blowup runs<='%m,K,r)
    if r:
        M=set(l for l in s.get_model() if l>0); col={k:(1 if v in M else 0) for k,v in e.x.items()}
        w=[next(k for k in range(m) if c[v][k] in M) for v in range(n)]
        print(valid(col,n,('K',3),b), ''.join(map(str,w)))
