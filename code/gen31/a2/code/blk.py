# find witness with few interval blocks (homogeneous blow-up structure; inside-block colour free but constant per block)
import sys; from ram import *; from check import valid
from pysat.card import CardEnc, EncType
rk=sys.argv[1]; a=int(sys.argv[2]); b=int(sys.argv[3]); n=int(sys.argv[4]); K=int(sys.argv[5])
e=build(n,(rk,a),b)
beta=[e.new() for i in range(n-1)]  # beta[i]: i,i+1 same block
for i in range(n-1):
    for j in range(n):
        if j in (i,i+1): continue
        p,q=e.X(i,j),e.X(i+1,j)
        e.cls+= [[-beta[i],-p,q],[-beta[i],p,-q]]
    # inside block colour constant: if beta[i] and beta[i+1] then x(i,i+1)=x(i+1,i+2) (covered by above with j) 
card=CardEnc.atmost(lits=[-v for v in beta],bound=K-1,top_id=e.nv,encoding=EncType.seqcounter)
with Solver(name='cadical195',bootstrap_with=e.cls+card.clauses) as s:
    r=s.solve(); print('blocks<=',K,r)
    if r:
        M=set(l for l in s.get_model() if l>0)
        col={k:(1 if v in M else 0) for k,v in e.x.items()}
        print(valid(col,n,(rk,a),b))
        br=[i+1 for i in range(n-1) if beta[i] not in M]; print('breaks',br)
        print(show(col,n))
