# enumerate all C5-blowup words (blue-cycle labels: blue iff labels differ by 0,+-1 mod 5) valid for K3 vs AP_b on n vertices
import sys, itertools
from apdp import longest_ap
from ram import Enc, add_blue_AP
from pysat.solvers import Solver
b=int(sys.argv[1]); n=int(sys.argv[2]); lim=int(sys.argv[3]) if len(sys.argv)>3 else 10**6
m=5
e=Enc(n); add_blue_AP(e,b)
c=[[e.new() for k in range(m)] for v in range(n)]
for v in range(n):
    e.cls.append(c[v])
    for k1 in range(m):
        for k2 in range(k1+1,m): e.cls.append([-c[v][k1],-c[v][k2]])
for i in range(n):
    for j in range(i+1,n):
        x=e.X(i,j)
        for k1 in range(m):
            for k2 in range(m):
                red = (k1-k2)%m in (2,3)
                e.cls.append([-c[i][k1],-c[j][k2], x if red else -x])
e.cls.append([c[0][0]])
words=set()
with Solver(name='cadical195',bootstrap_with=e.cls) as s:
    while s.solve() and len(words)<lim:
        M=set(l for l in s.get_model() if l>0)
        w=tuple(next(k for k in range(m) if c[v][k] in M) for v in range(n))
        # canonical up to reflection k->-k (first letter fixed 0)
        w2=tuple((-k)%5 for k in w)
        words.add(min(w,w2))
        s.add_clause([-c[v][w[v]] for v in range(n)])
        s.add_clause([-c[v][w2[v]] for v in range(n)])
def rl(w):
    out=[];
    for k,g in itertools.groupby(w): out.append('%d^%d'%(k,len(list(g))))
    return ' '.join(out)
for w in sorted(words, key=lambda w:(sum(1 for _ in itertools.groupby(w)),w)):
    L=longest_ap(n,lambda i,j: (w[i]-w[j])%5 in (0,1,4))
    assert L<b
    print(''.join(map(str,w)), '| runs:',rl(w))
print('count',len(words))
