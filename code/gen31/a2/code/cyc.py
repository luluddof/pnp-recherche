# blow-up of BLUE cycle C_m (blue iff labels equal or differ by +-1 mod m); red MC_a-free (or K_a), blue AP_b-free; runs<=K; enumerate
import sys, itertools
from apdp import longest_ap
from ram import Enc, add_blue_AP, add_red_MC, add_red_K
from pysat.solvers import Solver
from pysat.card import CardEnc, EncType
from check import valid
rk=sys.argv[1]; a=int(sys.argv[2]); b=int(sys.argv[3]); n=int(sys.argv[4]); m=int(sys.argv[5]); K=int(sys.argv[6]); lim=int(sys.argv[7]) if len(sys.argv)>7 else 1
e=Enc(n); add_blue_AP(e,b)
(add_red_MC if rk=='MC' else add_red_K)(e,a)
c=[[e.new() for k in range(m)] for v in range(n)]
for v in range(n):
    e.cls.append(c[v])
    for k1,k2 in itertools.combinations(range(m),2): e.cls.append([-c[v][k1],-c[v][k2]])
for i,j in itertools.combinations(range(n),2):
    x=e.X(i,j)
    for p in range(m):
        for q in range(m):
            blue=(p-q)%m in (0,1,m-1)
            e.cls.append([-c[i][p],-c[j][q], -x if blue else x])
same=[e.new() for v in range(n-1)]
for v in range(n-1):
    for p in range(m): e.cls.append([-same[v],-c[v][p],c[v+1][p]])
extra=CardEnc.atmost(lits=[-s for s in same],bound=K-1,top_id=e.nv,encoding=EncType.seqcounter).clauses if K<n else []
syms=[(s,o) for s in (1,-1) for o in range(m)]
L='ABCDEFGHIJKLMNOPQRSTUVWXYZ'
with Solver(name='cadical195',bootstrap_with=e.cls+extra) as s:
    cnt=0
    while cnt<lim and s.solve():
        cnt+=1
        M=set(l for l in s.get_model() if l>0); col={k:(1 if v in M else 0) for k,v in e.x.items()}
        w=[next(p for p in range(m) if c[v][p] in M) for v in range(n)]
        # normalize: first letter 0, then lexicographically min among symmetries
        best=min(tuple((sg*k+o)%m for k in w) for sg,o in syms)
        print(rk,a,b,n,'C%d'%m,'runs<=%d'%K, valid(col,n,(rk,a),b)[0], ''.join(L[k] for k in best), 'sizes',[best.count(k) for k in range(m)],flush=True)
        for sg,o in syms: s.add_clause([-c[v][(sg*w[v]+o)%m] for v in range(n)])
    if cnt==0: print(rk,a,b,n,'C%d'%m,'runs<=%d'%K,False)
