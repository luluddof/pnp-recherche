# fixed interval parts (blue cliques), each part split into <=2 classes (bit per vertex); colour between parts depends only on classes
import sys, itertools
from ram import build, show
from pysat.solvers import Solver
from check import valid
rk=sys.argv[1]; a=int(sys.argv[2]); b=int(sys.argv[3]); sizes=list(map(int,sys.argv[4].split(','))); nb=int(sys.argv[5]) if len(sys.argv)>5 else 2
n=sum(sizes); part=[]
for k,s in enumerate(sizes): part+=[k]*s
P=len(sizes)
e=build(n,(rk,a),b)
cl=[[e.new() for _ in range(nb)] for v in range(n)]
for v in range(n):
    e.cls.append(cl[v])
    for p,q in itertools.combinations(range(nb),2): e.cls.append([-cl[v][p],-cl[v][q]])
pi={}
for (P1,c1),(P2,c2) in itertools.combinations([(p,c) for p in range(P) for c in range(nb)],2):
    if P1!=P2: pi[(P1,c1,P2,c2)]=pi[(P2,c2,P1,c1)]=e.new()
for i,j in itertools.combinations(range(n),2):
    x=e.X(i,j)
    if part[i]==part[j]: e.cls.append([-x]); continue
    for c1 in range(nb):
        for c2 in range(nb):
            v=pi[(part[i],c1,part[j],c2)]
            e.cls+= [[-cl[i][c1],-cl[j][c2],-x,v],[-cl[i][c1],-cl[j][c2],x,-v]]
with Solver(name='cadical195',bootstrap_with=e.cls) as s:
    r=s.solve(); print(rk,a,b,'parts',sizes,'classes/part<=',nb,r,flush=True)
    if r:
        M=set(l for l in s.get_model() if l>0); col={k:(1 if v in M else 0) for k,v in e.x.items()}
        lab=[next(c for c in range(nb) if cl[v][c] in M) for v in range(n)]
        names=[chr(65+part[v]*nb+lab[v]) for v in range(n)]
        print(valid(col,n,(rk,a),b),'word',''.join(names))
        cls=sorted(set(names))
        print('blue cross pairs:',' '.join(p+q for p,q in itertools.combinations(cls,2) if any(col[(min(i,j),max(i,j))]==0 for i in range(n) for j in range(n) if names[i]==p and names[j]==q and i!=j) and part[names.index(p)]!=part[names.index(q)]))
