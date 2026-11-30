# interval parts (blue cliques) with red edges only between parts at index distance <= D; part index p(v) nondecreasing
import sys, itertools
from ram import Enc, add_blue_AP, show
from pysat.solvers import Solver
from check import valid
b=int(sys.argv[1]); n=int(sys.argv[2]); D=int(sys.argv[3]); P=int(sys.argv[4]); a_chk=int(sys.argv[5]) if len(sys.argv)>5 else D+2
e=Enc(n); add_blue_AP(e,b)
# order encoding: g[v][k] = part(v) >= k, k=1..P-1
g=[[e.new() for k in range(P)] for v in range(n)]  # g[v][0] unused (true)
for v in range(n):
    e.cls.append([g[v][0]])
    for k in range(1,P-1): e.cls.append([-g[v][k+1],g[v][k]])
    if v+1<n:
        for k in range(1,P): e.cls.append([-g[v][k],g[v+1][k]])
e.cls.append([-g[0][1]] if P>1 else [])
for i,j in itertools.combinations(range(n),2):
    x=e.X(i,j)
    # same part -> blue : if part(i)==part(j): for each k, not(g[j][k] and not g[i][k]) for all k  => blue
    # encode: x -> exists k: g[j][k] & -g[i][k]
    d=[e.new() for k in range(1,P)]
    for idx,k in enumerate(range(1,P)):
        e.cls+= [[-d[idx],g[j][k]],[-d[idx],-g[i][k]]]
    e.cls.append([-x]+d)
    # distance > D -> not red:  if part(j)-part(i) >= D+1 then blue: for k: g[j][k+D+1]... use: g[j][k] & -g[i][k-D] ... red forbidden
    for k in range(D+1,P):
        # part(j)>=k and part(i)<k-D  -> blue
        e.cls.append([-g[j][k], g[i][k-D], -x])
with Solver(name='cadical195',bootstrap_with=[c for c in e.cls if c]) as s:
    r=s.solve(); print('b',b,'n',n,'red dist<=',D,'parts<=',P,r,flush=True)
    if r:
        M=set(l for l in s.get_model() if l>0); col={k:(1 if v in M else 0) for k,v in e.x.items()}
        part=[sum(1 for k in range(1,P) if g[v][k] in M) for v in range(n)]
        print('MC%d check'%a_chk, valid(col,n,('MC',a_chk),b)); print('parts',part); print(show(col,n))
