# SAT: blow-up of an unknown m-class pattern (diagonal blue), arbitrary word; red K_a/MC_a-free, blue AP_b-free; runs<=K
import sys, itertools
from ram import Enc, add_blue_AP, add_red_K, add_red_MC, show
from pysat.solvers import Solver
from pysat.card import CardEnc, EncType
from check import valid
rk=sys.argv[1]; a=int(sys.argv[2]); b=int(sys.argv[3]); n=int(sys.argv[4]); m=int(sys.argv[5]); K=int(sys.argv[6])
e=Enc(n); add_blue_AP(e,b)
if rk=='K': add_red_K(e,a)
else: add_red_MC(e,a)
c=[[e.new() for k in range(m)] for v in range(n)]
pi={}
for k,l in itertools.combinations(range(m),2): pi[(k,l)]=pi[(l,k)]=e.new()
for v in range(n):
    e.cls.append(c[v])
    for k1,k2 in itertools.combinations(range(m),2): e.cls.append([-c[v][k1],-c[v][k2]])
for i,j in itertools.combinations(range(n),2):
    x=e.X(i,j)
    for k in range(m):
        e.cls.append([-c[i][k],-c[j][k],-x])
        for l in range(m):
            if l==k: continue
            e.cls.append([-c[i][k],-c[j][l],-x,pi[(k,l)]]); e.cls.append([-c[i][k],-c[j][l],x,-pi[(k,l)]])
# symmetry: class of first occurrence ordering: vertex 0 in class 0; first occurrences increasing
e.cls.append([c[0][0]])
for v in range(1,n):
    for k in range(1,m):
        # c[v][k] -> some u<v has class k-1
        e.cls.append([-c[v][k]]+[c[u][k-1] for u in range(v)])
same=[e.new() for v in range(n-1)]
for v in range(n-1):
    for k in range(m): e.cls.append([-same[v],-c[v][k],c[v+1][k]])
card=CardEnc.atmost(lits=[-s for s in same],bound=K-1,top_id=e.nv,encoding=EncType.seqcounter)
with Solver(name='cadical195',bootstrap_with=e.cls+card.clauses) as s:
    r=s.solve(); print(rk,a,b,n,'classes',m,'runs<=',K,r,flush=True)
    if r:
        M=set(l for l in s.get_model() if l>0)
        col={k:(1 if v in M else 0) for k,v in e.x.items()}
        w=[next(k for k in range(m) if c[v][k] in M) for v in range(n)]
        print(valid(col,n,(rk,a),b)); print('word',''.join('ABCDEFGHIJKLMNOP'[k] for k in w))
        used=sorted(set(w))
        print('red pattern:',[('ABCDEFGHIJKLMNOP'[k]+'ABCDEFGHIJKLMNOP'[l]) for k,l in itertools.combinations(used,2) if pi[(k,l)] in M])
