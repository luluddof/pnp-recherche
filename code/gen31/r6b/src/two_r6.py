# Independent re-encoding of step 9b (own indexing, own identification of facets, own constraint set; all 448 Q7 edges
# are SAT variables, A and F' fixed by unit clauses).
# usage: two_r6.py count            -> instance counts per ai (compare with A3b count_two.pkl)
#        two_r6.py solve ai_list sample_every solver enc  -> solve instances
import numpy as np, pickle, sys, time
from collections import defaultdict
from r6lib import *
from pysat.card import CardEnc, EncType
from pysat.formula import IDPool
from pysat.solvers import Solver
R=load_their('/tmp/claude-0/-home-user-pnp-recherche/2d12e629-e6d2-542b-bfc0-8b766f57383f/scratchpad/gen31/a3/q6orb132_good.pkl',6)
L=np.load('/tmp/claude-0/-home-user-pnp-recherche/2d12e629-e6d2-542b-bfc0-8b766f57383f/scratchpad/gen31/r6/L132_packed.npy'); N6=192
sizes=[]; P=None
# orbit index of each labelled graph: L was built rep by rep in this order; recompute orbit sizes
P=eauts(6); 
for x in R: sizes.append(len(orbit(P,x)))
ORB=np.repeat(np.arange(len(R)),sizes); assert len(ORB)==len(L)
X6=np.unpackbits(L,axis=1)[:,:N6]
E6=my_edges(6); half=[e for e,(u,v) in enumerate(E6) if u<32 and v<32]; assert len(half)==80
keys=defaultdict(list)
for i,kb in enumerate(map(bytes,np.packbits(X6[:,half],axis=1))): keys[kb].append(i)
E5=my_edges(5)
def instances(ai):
    A=R[ai]; out=[]
    for k in range(6):
        for c in range(2):
            # A restricted to x_k=c, read in H's frame: H-edge (w1,w2) (w<32) <-> A-edge (ins(w1,k,c),ins(w2,k,c))
            key=np.zeros(80,dtype=np.uint8)
            for j,e in enumerate(half):
                w1,w2=E6[e]; key[j]=A[my_eid(6,ins(w1,k,c),ins(w2,k,c))]
            for i in keys.get(bytes(np.packbits(key)),[]):
                if ORB[i]>=ai: out.append((k,c,i))
    return out
E7=my_edges(7); N7=448; S7=my_squares(7)
def encode(ai,k,c,i,enc,TOT=305,MD=43):
    A=R[ai]; H=X6[i]; fixed={}
    for e,(u,v) in enumerate(E6): fixed[my_eid(7,u,v)]=int(A[e])          # facet x7=0 (bit 6 = 0)
    for e,(w1,w2) in enumerate(E6):
        f=my_eid(7,ins(w1,k,c),ins(w2,k,c)); val=int(H[e])
        if f in fixed: assert fixed[f]==val, 'incompatible'
        fixed[f]=val
    assert len(fixed)==304
    cls=[[-(int(e)+1) for e in s] for s in S7]
    for f,val in fixed.items(): cls.append([f+1] if val else [-(f+1)])
    pool=IDPool(start_from=N7+1); lits=lambda es:[e+1 for e in es]
    cls+=CardEnc.equals(lits(range(N7)),bound=TOT,vpool=pool,encoding=enc).clauses
    for j in range(7):
        dj=[e for e,(u,v) in enumerate(E7) if (u^v)==(1<<j)]
        if j==6 or j==k: cls+=CardEnc.equals(lits(dj),bound=MD,vpool=pool,encoding=enc).clauses
        else: cls+=CardEnc.atleast(lits(dj),bound=MD,vpool=pool,encoding=enc).clauses
        for b in range(2):
            fj=[e for e,(u,v) in enumerate(E7) if (u^v)!=(1<<j) and ((u>>j)&1)==b]
            cls+=CardEnc.atmost(lits(fj),bound=132,vpool=pool,encoding=enc).clauses
    return cls
if __name__=='__main__':
    if sys.argv[1]=='count':
        per=[]
        for ai in range(len(R)): per.append(len(instances(ai)))
        ref=pickle.load(open('/tmp/claude-0/-home-user-pnp-recherche/2d12e629-e6d2-542b-bfc0-8b766f57383f/scratchpad/gen31/a3b/res/count_two.pkl','rb'))
        print('total',sum(per),'match A3b per-ai:',all(per[a]==so for a,s,so in ref), [ (a,per[a],so) for a,s,so in ref if per[a]!=so][:10])
    else:
        TOT=int(sys.argv[6]) if len(sys.argv)>6 else 305; MD=int(sys.argv[7]) if len(sys.argv)>7 else 43
        ais=[int(t) for t in sys.argv[2].split(',')]; every=int(sys.argv[3]); sname=sys.argv[4]; enc=getattr(EncType,sys.argv[5])
        log=open('../two_r6.log','a')
        for ai in ais:
            ins_=instances(ai); t=time.time(); nsat=0; ns=0
            for idx_,(k,c,i) in enumerate(ins_):
                if idx_%every: continue
                cls=encode(ai,k,c,i,enc,TOT,MD); s=Solver(name=sname,bootstrap_with=cls); r=s.solve()
                if r:
                    m=s.get_model(); g=np.array([1 if m[e]>0 else 0 for e in range(N7)]); nsat+=1
                    print('SAT!',ai,k,c,i,'edges',g.sum(),'C4',c4count(7,g,S7),'dirs',[int(g[j*64:(j+1)*64].sum()) for j in range(7)],'facets',[int(sum(g[e] for e,(u,v) in enumerate(E7) if (u^v)!=(1<<j) and ((u>>j)&1)==b)) for j in range(7) for b in range(2)],flush=True); pickle.dump((ai,k,c,i,g),open(f'../SAT_{TOT}_{ai}_{k}_{c}_{i}.pkl','wb'))
                s.delete(); ns+=1
            msg=f'TOT {TOT} MD {MD} ai {ai} inst {len(ins_)} solved {ns} sat {nsat} solver {sname} enc {sys.argv[5]} t {round(time.time()-t,1)}'
            print(msg,flush=True); log.write(msg+'\n'); log.flush()
