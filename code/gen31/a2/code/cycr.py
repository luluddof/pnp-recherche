# blue C_m blow-up words avoiding blue AP_b AND blue reversed AP_b; red MC_a; runs<=K; enumerate few
import sys, itertools
from ram import Enc, add_blue_AP, add_red_MC
from pysat.solvers import Solver
from pysat.card import CardEnc, EncType
a=int(sys.argv[1]); b=int(sys.argv[2]); n=int(sys.argv[3]); m=int(sys.argv[4]); K=int(sys.argv[5]); lim=int(sys.argv[6]) if len(sys.argv)>6 else 3
e=Enc(n); add_blue_AP(e,b); add_red_MC(e,a)
e2=Enc(n); e2.nv=e.nv; e2.x={(i,j):e.x[(n-1-j,n-1-i)] for (i,j) in e.x}; add_blue_AP(e2,b); e.nv=e2.nv; e.cls+=e2.cls
c=[[e.new() for k in range(m)] for v in range(n)]
for v in range(n):
    e.cls.append(c[v])
    for k1,k2 in itertools.combinations(range(m),2): e.cls.append([-c[v][k1],-c[v][k2]])
for i,j in itertools.combinations(range(n),2):
    x=e.X(i,j)
    for p in range(m):
        for q in range(m):
            e.cls.append([-c[i][p],-c[j][q], -x if (p-q)%m in (0,1,m-1) else x])
same=[e.new() for v in range(n-1)]
for v in range(n-1):
    for p in range(m): e.cls.append([-same[v],-c[v][p],c[v+1][p]])
extra=CardEnc.atmost(lits=[-s for s in same],bound=K-1,top_id=e.nv,encoding=EncType.seqcounter).clauses if K<n else []
L='ABCDEFGHIJKLMNOP'; syms=[(s,o) for s in (1,-1) for o in range(m)]
with Solver(name='cadical195',bootstrap_with=e.cls+extra) as s:
    cnt=0
    while cnt<lim and s.solve():
        cnt+=1; M=set(l for l in s.get_model() if l>0)
        w=[next(p for p in range(m) if c[v][p] in M) for v in range(n)]
        best=min(tuple((sg*k+o)%m for k in w) for sg,o in syms)
        print('MC%d AP%d(+rev) n=%d C%d runs<=%d'%(a,b,n,m,K),''.join(L[k] for k in best),[best.count(k) for k in range(m)],flush=True)
        for sg,o in syms: s.add_clause([-c[v][(sg*w[v]+o)%m] for v in range(n)])
    if cnt==0: print('MC%d AP%d(+rev) n=%d C%d runs<=%d'%(a,b,n,m,K),False)
