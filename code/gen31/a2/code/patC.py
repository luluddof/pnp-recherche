# blow-up: classes A..E with fixed C5 pattern (blue cycle A-B-C-D-E) + extra classes Q0..Q(x-1) blue cliques; Q-relations free
import sys, itertools
from ram import Enc, add_blue_AP, add_red_K, add_red_MC, show
from pysat.solvers import Solver
from pysat.card import CardEnc, EncType
from check import valid
rk=sys.argv[1]; a=int(sys.argv[2]); b=int(sys.argv[3]); n=int(sys.argv[4]); X=int(sys.argv[5]); K=int(sys.argv[6]) if len(sys.argv)>6 else 10**6
C=int(sys.argv[7]) if len(sys.argv)>7 else 5
names=[chr(65+i) for i in range(C)]+['Q%d'%i for i in range(X)]; m=len(names)
BL={(names[i],names[(i+1)%C]) for i in range(C)}
e=Enc(n); add_blue_AP(e,b)
if rk=='K': add_red_K(e,a)
else: add_red_MC(e,a)
pi={}
for k,l in itertools.combinations(range(m),2):
    if k<C and l<C:
        v=e.new(); pi[(k,l)]=pi[(l,k)]=v
        blue=(names[k],names[l]) in BL or (names[l],names[k]) in BL
        e.cls.append([-v] if blue else [v])
    else:
        v=e.new(); pi[(k,l)]=pi[(l,k)]=v
c=[[e.new() for k in range(m)] for v in range(n)]
for v in range(n):
    e.cls.append(c[v])
    for k1,k2 in itertools.combinations(range(m),2): e.cls.append([-c[v][k1],-c[v][k2]])
for i,j in itertools.combinations(range(n),2):
    x=e.X(i,j)
    for k in range(m):
        e.cls.append([-c[i][k],-c[j][k],-x])
        for l in range(m):
            if l!=k:
                e.cls.append([-c[i][k],-c[j][l],-x,pi[(k,l)]]); e.cls.append([-c[i][k],-c[j][l],x,-pi[(k,l)]])
same=[e.new() for v in range(n-1)]
for v in range(n-1):
    for k in range(m): e.cls.append([-same[v],-c[v][k],c[v+1][k]])
extra=CardEnc.atmost(lits=[-s for s in same],bound=K-1,top_id=e.nv,encoding=EncType.seqcounter).clauses if K<n else []
with Solver(name='cadical195',bootstrap_with=e.cls+extra) as s:
    r=s.solve(); print(rk,a,b,n,'C5+%dQ'%X,'runs<=',K,r,flush=True)
    if r:
        M=set(l for l in s.get_model() if l>0); col={k:(1 if v in M else 0) for k,v in e.x.items()}
        w=[names[next(k for k in range(m) if c[v][k] in M)] for v in range(n)]
        print(valid(col,n,(rk,a),b)); print('word',' '.join(w))
        print('Q blue to:',{names[k]:[names[l] for l in range(m) if l!=k and pi[(k,l)] not in M] for k in range(C,m)})
