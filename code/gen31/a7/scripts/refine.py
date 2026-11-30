# Refine hard cubes: pick an undetermined pair (i,j) of labeled blocks in the same labeled component;
# subcubes: p_ij=0, or p_ij=1 with matching = conjugacy rep pi (valid: residual group is diag S5 on the component).
import sys, itertools, json, time, os
sys.path.insert(0,'.')
from encd import partner
from cubes import make, lex_clauses, gen_cubes, cube_clauses
from k2 import reps_pi, centralizer
from pysat.card import CardEnc, EncType
from pysat.solvers import Solver
def components(c):
    # labeled blocks connected via pm edges
    lab=c['labeled']; par={x:x for x in lab}
    def f(x):
        while par[x]!=x: x=par[x]
        return x
    for a,b in c['pm']: par[f(a)]=f(b)
    comp={}
    for x in lab: comp.setdefault(f(x),[]).append(x)
    return list(comp.values())
def subcubes(c):
    comps=components(c)
    assert len(comps)==1, comps
    lab=c['labeled']
    known=set(tuple(sorted(x)) for x in c['pm'])|set(tuple(sorted(x)) for x in c['notp'])
    cand=[(i,j) for i,j in itertools.combinations(sorted(lab),2) if j!=partner(i) and (i,j) not in known]
    i,j=cand[0]
    out=[dict(c,zero=[(i,j)],pi=None)]
    for k in range(len(reps_pi)): out.append(dict(c,zero=[],pi=(i,j,k)))
    return out
def sub_clauses(sc,pool,E,B,e,p,s_):
    c=dict(sc); pi=sc['pi']
    cl=cube_clauses(c,pool,E,B,e,p,s_,lex=False)
    for (i,j) in sc['zero']: cl.append([-p[i,j]])
    perms=[]
    for u in c['free']:
        for k in range(s_-1): perms.append({B[u][k]:B[u][k+1],B[u][k+1]:B[u][k]})
    if pi is None:
        for k in range(s_-1):
            s={}
            for u in c['labeled']: s[B[u][k]]=B[u][k+1]; s[B[u][k+1]]=B[u][k]
            perms.append(s)
    else:
        i,j,k=pi; P=reps_pi[k]
        for t in range(5): cl.append([e(B[i][t],B[j][P[t]])])
        C=centralizer(P)
        if len(C)>30: C=[s for s in C if sum(1 for t in range(5) if s[t]!=t)==2]
        for s in C: perms.append({B[u][t]:B[u][s[t]] for u in c['labeled'] for t in range(5)})
    cl+=lex_clauses(pool,E,B,e,perms,('r',str(pi),str(sc['zero'])))
    return cl
if __name__=='__main__':
    ids=[int(x) for x in sys.argv[1].split(',')]
    cubes=gen_cubes(8)
    pool,E,base,B,e,p,nonp,s_=make(8,True)
    log='../refine.log'; done=set()
    if os.path.exists(log):
        for line in open(log):
            if line.startswith('{'): done.add(tuple(json.loads(line)['key']))
            if line.startswith('START'): done.add(tuple(json.loads(line[6:])))
    S=Solver(name='cadical195',bootstrap_with=base); L=open(log,'a'); T0=time.time()
    for ci in ids:
        for si,sc in enumerate(subcubes(cubes[ci])):
            key=(ci,si)
            if key in done: continue
            if time.time()-T0>float(os.environ.get('BUDGET','520')): sys.exit()
            sel=pool.id(('rsel',ci,si))
            for x in sub_clauses(sc,pool,E,B,e,p,s_): S.add_clause(x+[-sel])
            L.write('START '+json.dumps(list(key))+'\n'); L.flush(); t=time.time()
            r=S.solve(assumptions=[sel])
            L.write(json.dumps(dict(key=key,zero=sc['zero'],pi=sc['pi'],res=r,t=round(time.time()-t,2)))+'\n'); L.flush()
            if r:
                import verify
                g=verify.full_graph(E,S.get_model(),8); print('SOLUTION',key,verify.check(g),flush=True)
                open('../SOLUTION_r_%d_%d.txt'%key,'w').write(json.dumps([sorted(x) for x in g])); sys.exit()
            S.add_clause([-sel])
    print('refine done',ids,flush=True)
