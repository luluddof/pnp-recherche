# k_max = 2 case: perfect-matching graph P (on blocks 1..8) is a 2-factor of CP(4); label along cycles, fix closing permutation by conjugacy class.
import sys, itertools, json, time, os
sys.path.insert(0,'.')
from encd import partner
from cubes import make, lex_clauses
from pysat.card import CardEnc, EncType
from pysat.solvers import Solver
blocks=list(range(1,9))
allowed=[(i,j) for i,j in itertools.combinations(blocks,2) if j!=partner(i)]
def two_factors():
    res=set()
    def rec(deg,edges,idx):
        if idx==len(allowed):
            if all(deg[v]==2 for v in blocks): res.add(frozenset(edges))
            return
        i,j=allowed[idx]
        # prune: vertex i finished? all edges with smaller index processed
        if deg[i]<2 and deg[j]<2:
            deg[i]+=1;deg[j]+=1; rec(deg,edges+[(i,j)],idx+1); deg[i]-=1;deg[j]-=1
        rec(deg,edges,idx+1)
    rec({v:0 for v in blocks},[],0)
    return res
def H():
    G=[]
    for perm in itertools.permutations(range(4)):
        for flips in itertools.product((0,1),repeat=4):
            m={}
            for p in range(4):
                for t in range(2):
                    m[2*p+1+t]=2*perm[p]+1+(t^flips[p])
            G.append(m)
    return G
def canon(F,Hg):
    return min(tuple(sorted(tuple(sorted((h[a],h[b]))) for a,b in F)) for h in Hg)
def cycles(F):
    adj={v:[] for v in blocks}
    for a,b in F: adj[a].append(b); adj[b].append(a)
    seen=set(); cyc=[]
    for s in blocks:
        if s in seen: continue
        c=[s]; seen.add(s); prev=None; cur=s
        while True:
            nx=[x for x in adj[cur] if x!=prev and x not in seen]
            if not nx: break
            prev,cur=cur,nx[0]; c.append(cur); seen.add(cur)
        cyc.append(c)
    return cyc
reps_pi=[(0,1,2,3,4),(1,0,2,3,4),(1,0,3,2,4),(1,2,0,3,4),(1,2,0,4,3),(1,2,3,0,4),(1,2,3,4,0)]
def compose(a,b): return tuple(a[b[k]] for k in range(5))
def centralizer(pi):
    return [s for s in itertools.permutations(range(5)) if compose(s,pi)==compose(pi,s) and s!=tuple(range(5))]
if __name__=='__main__':
    Hg=H(); TF=two_factors(); R=sorted(set(canon(F,Hg) for F in TF))
    print('2-factors',len(TF),'classes',len(R),flush=True)
    for F in R: print(F, [len(c) for c in cycles(F)])
    cases=[]
    for F in R:
        cyc=cycles(F)
        for pis in itertools.product(range(len(reps_pi)),repeat=len(cyc)):
            cases.append((F,cyc,pis))
    print('cases',len(cases),flush=True)
    if len(sys.argv)>1 and sys.argv[1]=='list': sys.exit()
    pool,E,base,B,e,p,nonp,s_=make(8,True)
    log='../k2.log'; done=set()
    if os.path.exists(log):
        for line in open(log):
            if line.startswith('{'): done.add(json.loads(line)['i'])
            if line.startswith('START'): done.add(int(line.split()[1]))
    S=Solver(name='cadical195',bootstrap_with=base); L=open(log,'a'); T0=time.time()
    for ci,(F,cyc,pis) in enumerate(cases):
        if ci in done: continue
        if time.time()-T0>float(os.environ.get('BUDGET','520')): break
        sel=pool.id(('k2sel',ci)); cl=[]
        Fs=set(F)
        for (i,j) in allowed: cl.append([p[i,j]] if (i,j) in Fs else [-p[i,j]])
        perms=[]
        for c,pi_i in zip(cyc,pis):
            pi=reps_pi[pi_i]
            for a,b in zip(c,c[1:]):
                for k in range(5): cl.append([e(B[a][k],B[b][k])])
            a,b=c[-1],c[0]
            for k in range(5): cl.append([e(B[a][k],B[b][pi[k]])])
            C=centralizer(pi)
            if len(C)>30: C=[s for s in C if sum(1 for k in range(5) if s[k]!=k)==2]
            for s in C:
                perms.append({B[u][k]:B[u][s[k]] for u in c for k in range(5)})
        # derived (P): k_max=2 => no full vertices
        for w in range(9,49): cl.append([-pool.id(('full',w))])
        cl+=lex_clauses(pool,E,B,e,perms,('k2',ci))
        for x in cl: S.add_clause(x+[-sel])
        L.write('START %d\n'%ci); L.flush(); t=time.time()
        r=S.solve(assumptions=[sel])
        L.write(json.dumps(dict(i=ci,F=F,cyc=cyc,pis=pis,res=r,t=round(time.time()-t,2)))+'\n'); L.flush()
        if r:
            import verify
            g=verify.full_graph(E,S.get_model(),8); print('SOLUTION',ci,verify.check(g),flush=True)
            open('../SOLUTION_k2_%d.txt'%ci,'w').write(json.dumps([sorted(x) for x in g])); break
        S.add_clause([-sel])
    print('k2 processed until',ci,flush=True)
