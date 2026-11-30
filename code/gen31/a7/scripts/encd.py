# Encoding for C4-free graph on 49 vertices, delta>=7, rooted at a degree-8 vertex v.
# vertex 0 = v; 1..8 = N(v), matching (1,2),(3,4),(5,6),(7,8); block of u (u=1..8): B[u] = 9+5(u-1) .. 13+5(u-1)
import itertools, sys
from pysat.formula import IDPool, CNF
from pysat.card import CardEnc, EncType
def partner(u): return u+1 if u%2==1 else u-1
def build(case='i', lex=True, lexlen=None, redundant=True, d=8, slack=1, tri=False):
    s_=d-3; n=(d-1)**2
    B={u:list(range(d+1+s_*(u-1),d+1+s_*u)) for u in range(1,d+1)}
    blk={w:u for u in B for w in B[u]}
    N2=list(range(d+1,n))
    pool=IDPool(); E={}
    for a,b in itertools.combinations(N2,2):
        ua,ub=blk[a],blk[b]
        if ua==partner(ub): continue
        E[a,b]=pool.id(('e',a,b))
    def e(a,b):
        if a>b: a,b=b,a
        return E.get((a,b))
    cls=[]
    adjl={w:[] for w in N2}
    for (a,b),var in E.items(): adjl[a].append((b,var)); adjl[b].append((a,var))
    # at most 1 neighbour per block (incl. own block)
    for w in N2:
        for u in B:
            lits=[e(w,x) for x in B[u] if x!=w and e(w,x)]
            for l1,l2 in itertools.combinations(lits,2): cls.append([-l1,-l2])
    # C4-free inside N2: pairs a,b at most one common neighbour (in N2)
    for a,b in itertools.combinations(N2,2):
        if blk[a]==blk[b]: continue  # handled by block constraints
        common=[]
        for c in N2:
            if c in (a,b): continue
            ea,eb=e(a,c),e(b,c)
            if ea and eb: common.append((ea,eb))
        for (p1,p2),(q1,q2) in itertools.combinations(common,2):
            cls.append([-p1,-p2,-q1,-q2])
    # degree: at most one of the 7 allowed slots empty
    slot={}
    for w in N2:
        slots=[]
        for u in B:
            if u==partner(blk[w]): continue
            lits=[e(w,x) for x in B[u] if x!=w]
            slots.append(lits)
        for ss in itertools.combinations(slots,slack+1): cls.append([l for s_l in ss for l in s_l])
        # full indicator f_w <-> all 7 slots used
        f=pool.id(('full',w)); slot[w]=f
        # f -> each slot used ; (all used) -> f is implied via: not f -> some slot empty
        for s in slots: cls.append([-f]+s)
        # not f -> at least one slot empty: encode by aux: for each slot s, emp_s <-> not OR(s)
        emps=[]
        for i,s in enumerate(slots):
            em=pool.id(('emp',w,i)); emps.append(em)
            for l in s: cls.append([-em,-l])
        cls.append([f]+emps)
    if redundant:
        # degree-8 vertices form an independent set (they're the 'full' N2 vertices; v's nbrs have deg 7)
        for (a,b),var in E.items(): cls.append([-var,-slot[a],-slot[b]])
    if tri:
        # every N2 vertex lies in a triangle; a full (deg-8) vertex: each neighbour forms a triangle with it
        for w in N2:
            inblk=[e(w,y) for y in B[blk[w]] if y!=w]
            if redundant: cls.append([-slot[w]]+inblk)
            tris=[]
            for (y,ey) in adjl[w]:
                cand=[]
                for (z,ez) in adjl[w]:
                    if z<=y and False: pass
                    eyz=e(y,z) if z!=y else None
                    if eyz:
                        t=pool.id(('t',)+tuple(sorted((w,y,z))))
                        cls+=[[-t,ey],[-t,ez],[-t,eyz]]
                        cand.append(t)
                tris+=cand
                if redundant: cls.append([-slot[w],-ey]+cand)
            cls.append(inblk+tris)
    # WLOG fixed matchings
    fixed=[]
    A1,A3=B[1],B[3]
    for k in range(s_): fixed.append(e(A1[k],A3[k]))
    if case=='i':
        A5=B[5]
        for k in range(s_): fixed.append(e(A1[k],A5[k]))
        free_blocks=[2,4]+list(range(6,d+1)); diag=[1,3,5]
    elif case=='ii':
        A4=B[4]
        for k in range(s_): fixed.append(e(A1[k],A4[k]))
        free_blocks=[2]+list(range(5,d+1)); diag=[1,3,4]
    else:
        free_blocks=[2]+list(range(4,d+1)); diag=[1,3]
    if case=='bare': fixed=[]
    for l in fixed: cls.append([l])
    # lex-leader constraints
    if lex:
        order=sorted(E.keys())
        X=[E[k] for k in order]
        def perm_vec(sig):
            out=[]
            for (a,b) in order:
                a2,b2=sig.get(a,a),sig.get(b,b)
                out.append(e(a2,b2))
            return out
        perms=[]
        for u in free_blocks:
            for k in range(s_-1): perms.append({B[u][k]:B[u][k+1],B[u][k+1]:B[u][k]})
        for k in range(s_-1):
            s={}
            for u in diag: s[B[u][k]]=B[u][k+1]; s[B[u][k+1]]=B[u][k]
            perms.append(s)
        for sig in perms:
            Y=perm_vec(sig)
            pairs=[(xx,yy) for xx,yy in zip(X,Y) if xx!=yy]
            if lexlen: pairs=pairs[:lexlen]
            # X >=lex Y  (lex-max representative): encode with eq-prefix vars
            prev=None
            for i,(xx,yy) in enumerate(pairs):
                # if prefix equal then xx>=yy : (prev_eq -> (xx or not yy))
                if prev is None: cls.append([xx,-yy])
                else: cls.append([-prev,xx,-yy])
                if i==len(pairs)-1: break
                eq=pool.id(('eq',id(sig),i))
                # eq -> prev and xx==yy  (only need eq implied direction: (prev & xx==yy) -> eq)
                if prev is None:
                    cls.append([eq,-xx,-yy]); cls.append([eq,xx,yy])
                else:
                    cls.append([eq,-prev,-xx,-yy]); cls.append([eq,-prev,xx,yy])
                prev=eq
    return pool,E,cls,B
if __name__=='__main__':
    case=sys.argv[1]; out=sys.argv[2]; d=int(sys.argv[3]) if len(sys.argv)>3 else 8
    lex = case!='none'
    pool,E,cls,B=build(case if case!='none' else 'bare', lex=lex, d=d)
    cnf=CNF(from_clauses=cls); cnf.to_file(out)
    print('vars',pool.top,'edgevars',len(E),'clauses',len(cls))
