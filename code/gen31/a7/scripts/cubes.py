# Cube-and-conquer for the d=8 (49-vertex) rooted encoding.
import sys, itertools, time, json, os
sys.path.insert(0,'.')
from encd import build, partner
from pysat.card import CardEnc, EncType
from pysat.solvers import Solver
def make(d=8, tri=False):
    s_=d-3
    pool,E,cls,B=build('bare',lex=False,d=d,tri=tri)
    def e(a,b):
        if a>b: a,b=b,a
        return E.get((a,b))
    blocks=list(range(1,d+1))
    nonp={i:[j for j in blocks if j!=i and j!=partner(i)] for i in blocks}
    # used(w,j)
    used={}
    for i in blocks:
        for w in B[i]:
            for j in nonp[i]:
                u=pool.id(('used',w,j)); used[w,j]=u
                lits=[e(w,y) for y in B[j]]
                cls.append([-u]+lits)
                for l in lits: cls.append([u,-l])
    p={}
    for i,j in itertools.combinations(blocks,2):
        if j==partner(i): continue
        v=pool.id(('perf',i,j)); p[i,j]=p[j,i]=v
        cls.append([v]+[-used[w,j] for w in B[i]])
        for w in B[i]: cls.append([-v,used[w,j]])
        for y in B[j]: cls.append([-v,used[y,i]])
    # redundant counting (P): for block i, sum_j M_ij + 2 m_i = 30 + f_i >= 30 (d=8), M_ij<=5 (perfect) else <=4
    # => k_i + 2 m_i >= d-2 where k_i=#perfect partners, m_i=#internal edges (<= (d-3)//2)
    for i in blocks:
        P_=[p[i,j] for j in nonp[i]]
        inner=[e(a,b) for a,b in itertools.combinations(B[i],2)]
        m1=pool.id(('m1',i)); m2=pool.id(('m2',i))
        cls.append([-m1]+inner)
        c2=CardEnc.atleast(lits=inner,bound=2,vpool=pool,encoding=EncType.seqcounter).clauses
        cls+=[[-m2]+x for x in c2]
        cls.append([-m2,m1])
        # k_i >= d-2-2*m_i
        for need,cond in ((len(P_),[m1]),(len(P_)-2,[m2]),(len(P_)-4,[])):
            if need<=0: continue
            c=CardEnc.atleast(lits=P_,bound=need,vpool=pool,encoding=EncType.seqcounter).clauses
            cls+=[x+cond for x in c]
    return pool,E,cls,B,e,p,nonp,s_
def lex_clauses(pool,E,B,e,perms,tag):
    order=sorted(E.keys()); X=[E[k] for k in order]; out=[]
    for n_,sig in enumerate(perms):
        Y=[e(sig.get(a,a),sig.get(b,b)) for (a,b) in order]
        pairs=[(x,y) for x,y in zip(X,Y) if x!=y]
        prev=None
        for i,(x,y) in enumerate(pairs):
            out.append(([x,-y] if prev is None else [-prev,x,-y]))
            if i==len(pairs)-1: break
            eq=pool.id(('eq',tag,n_,i))
            if prev is None: out+= [[eq,-x,-y],[eq,x,y]]
            else: out+= [[eq,-prev,-x,-y],[eq,-prev,x,y]]
            prev=eq
    return out
def gen_cubes(d=8):
    # level 1: S = exact set of perfect partners of block 1 (block 1 has max #perfect partners)
    if d==8:
        reps=[[3,5],[3,5,7],[3,4],[3,4,5],[3,4,5,7],[3,4,5,6],[3,4,5,6,7],[3,4,5,6,7,8]]
    elif d==6:
        reps=[[3,5],[3,4],[3,4,5],[3,4,5,6]]
    cubes=[]
    blocks=list(range(1,d+1))
    for S in reps:
        labeled=[1]+S
        pm=[(1,j) for j in S]; notp=[(1,j) for j in range(3,d+1) if j not in S]
        U=[j for j in blocks if j not in labeled]
        def rec(idx,labeled,pm,notp,free):
            if idx==len(U):
                cubes.append(dict(S=S,labeled=list(labeled),pm=list(pm),notp=list(notp),free=list(free))); return
            j=U[idx]
            cands=[L for L in labeled if L!=partner(j)]
            for r,L in enumerate(cands):
                rec(idx+1,labeled+[j],pm+[(L,j)],notp+[(j,c) for c in cands[:r]],free)
            rec(idx+1,labeled,pm,notp+[(j,c) for c in cands],free+[j])
        rec(0,labeled,pm,notp,[])
    return cubes
def cube_clauses(cube,pool,E,B,e,p,s_,lex=True):
    cl=[]
    k1=len(cube['S'])
    for (i,j) in cube['pm']:
        for k in range(s_): cl.append([e(B[i][k],B[j][k])])
    for (i,j) in cube['notp']: cl.append([-p[i,j]])
    # block 1 has max number of perfect partners
    blocks=sorted(B)
    for i in blocks:
        lits=[p[i,j] for j in blocks if (i,j) in p]
        if k1<len(lits):
            cl+=CardEnc.atmost(lits=lits,bound=k1,vpool=pool,encoding=EncType.seqcounter).clauses
    if lex:
        perms=[]
        for u in cube['free']:
            for k in range(s_-1): perms.append({B[u][k]:B[u][k+1],B[u][k+1]:B[u][k]})
        if os.environ.get('FULLDIAG'):
            for sg in itertools.permutations(range(s_)):
                if sg==tuple(range(s_)): continue
                perms.append({B[u][k]:B[u][sg[k]] for u in cube['labeled'] for k in range(s_)})
        else:
          for k in range(s_-1):
            s={}
            for u in cube['labeled']: s[B[u][k]]=B[u][k+1]; s[B[u][k+1]]=B[u][k]
            perms.append(s)
        cl+=lex_clauses(pool,E,B,e,perms,'c')
    return cl
if __name__=='__main__':
    d=int(sys.argv[1]); tl=float(sys.argv[2]); tri=sys.argv[3]=='tri'; start=int(sys.argv[4]) if len(sys.argv)>4 else 0
    sel=sys.argv[5] if len(sys.argv)>5 else None
    cubes=gen_cubes(d); print('cubes',len(cubes),flush=True)
    import collections; print(collections.Counter(tuple(c['S']) for c in cubes),flush=True)
    from threading import Timer
    pool,E,base,B,e,p,nonp,s_=make(d,tri)
    import verify, os
    log='../cubes_d%d%s_%s.log'%(d,'_tri' if tri else '',os.environ.get('LOGTAG','v2'))
    done=set()
    for line in (open('../cubes_d8_tri_v1.log') if (d==8 and not os.environ.get('LOGTAG')) else []):
        if line.startswith('{'): done.add(json.loads(line)['i'])
    if os.path.exists(log):
        for line in open(log):
            if line.startswith('{'): done.add(json.loads(line)['i'])
            if line.startswith('START'): done.add(int(line.split()[1]))  # started but unfinished -> hard, skipped
    T0=time.time(); budget=float(os.environ.get('BUDGET','540'))
    S=Solver(name='cadical195',bootstrap_with=base)
    L=open(log,'a')
    for ci,c in enumerate(cubes):
        if ci in done: continue
        if os.environ.get('SKIP2') and len(c['S'])==2: continue
        if len(c['S'])<int(os.environ.get('MINS','0')): continue
        if time.time()-T0>budget: print('budget reached',flush=True); break
        sel_=pool.id(('sel',ci))
        cl=cube_clauses(c,pool,E,B,e,p,s_)
        for x in cl: S.add_clause(x+[-sel_])
        t=time.time()
        L.write('START %d\n'%ci); L.flush()
        r=S.solve(assumptions=[sel_])
        dt=time.time()-t
        out=dict(i=ci,S=c['S'],pm=c['pm'],free=c['free'],res=r,t=round(dt,2))
        L.write(json.dumps(out)+'\n'); L.flush()
        if r:
            g=verify.full_graph(E,S.get_model(),d); print('SOLUTION',ci,verify.check(g),flush=True)
            open('../SOLUTION_%d_%d.txt'%(d,ci),'w').write(json.dumps([sorted(x) for x in g]))
            break
        S.add_clause([-sel_])
    print('processed until',ci,'elapsed',round(time.time()-T0,1),flush=True)
