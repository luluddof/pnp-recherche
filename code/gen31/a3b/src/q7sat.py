# Q7 SAT: dim 6 (top) = min-M dim; A (x6=0) fixed to a 132-rep; B (x6=1) with eB edges, maximal in its Q6 if eB<132;
# |M6| = m0 ; all |M_j| >= m0 ; all 14 Q6 facets <= 132 (f(6)=132 proven) ; total = T
import sys,time,pickle,numpy as np
from qc import *
from pysat.card import CardEnc,EncType
from pysat.formula import IDPool,CNF
from pysat.solvers import Solver
T=int(sys.argv[1]); eB=int(sys.argv[2]); r0=int(sys.argv[3]); r1=int(sys.argv[4]); dump=len(sys.argv)>5 and sys.argv[5]=='dump'
n=7; h=64; E,idx,S=squares(n); N=len(E); Es,idxs,Ss=squares(6); Ns=len(Es)
side0=[idx[(u,w)] for (u,w) in Es]; side1=[idx[(u+h,w+h)] for (u,w) in Es]
m0=T-132-eB
d=pickle.load(open('../q6orb132_good.pkl','rb'))
reps=[]
for k in d:
    w=np.frombuffer(k,dtype=np.uint64); reps.append(np.array([(int(w[p>>6])>>(63-(p&63)))&1 for p in range(Ns)],dtype=np.uint8))
def mat(j): return [k for k,(u,w) in enumerate(E) if (u^w)==(1<<j)]
def facet(j,b): return [k for k,(u,w) in enumerate(E) if (u^w)!=(1<<j) and ((u>>j)&1)==b]
sq6=[[] for _ in range(Ns)]
for s in Ss:
    for e in s: sq6[e].append(s)
for ri in range(r0,min(r1,len(reps))):
    x=reps[ri]; t=time.time()
    pool=IDPool(start_from=N+1)
    cls=[[-(p+1),-(q+1),-(r+1),-(s+1)] for p,q,r,s in S]
    for i in range(Ns): cls.append([side0[i]+1] if x[i] else [-(side0[i]+1)])
    cls+=CardEnc.equals([e+1 for e in side1],bound=eB,vpool=pool,encoding=EncType.seqcounter).clauses
    cls+=CardEnc.equals([e+1 for e in mat(6)],bound=m0,vpool=pool,encoding=EncType.seqcounter).clauses
    for j in range(6):
        cls+=CardEnc.atleast([e+1 for e in mat(j)],bound=m0,vpool=pool,encoding=EncType.seqcounter).clauses
        for b in (0,1):
            cls+=CardEnc.atmost([e+1 for e in facet(j,b)],bound=132,vpool=pool,encoding=EncType.seqcounter).clauses
    if eB<132:
        for e in range(Ns):
            cl=[side1[e]+1]
            for s in sq6[e]:
                a=pool.id(('sq',e,s)); cl.append(a)
                for f in s:
                    if f!=e: cls.append([-a,side1[f]+1])
            cls.append(cl)
    if dump:
        CNF(from_clauses=cls).to_file(f'../cnf/q7_T{T}_B{eB}_rep{ri}.cnf'); continue
    s=Solver(name='cadical195',bootstrap_with=cls)
    r=s.solve()
    if r:
        m=s.get_model(); y=[i for i in range(N) if m[i]>0]
        print('SAT!!',ri,check(n,[E[i] for i in y]),flush=True)
        pickle.dump(y,open(f'../q7_sol_T{T}_rep{ri}.pkl','wb'))
    s.delete()
    print('rep',ri,'T',T,'eB',eB,'m0',m0,'res',r,'t',round(time.time()-t,1),flush=True)
