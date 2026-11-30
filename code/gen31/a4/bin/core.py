import itertools
def popc(x): return bin(x).count('1')
def is_intercalate(C):
    r=len(C); s=len(C[0])
    for i in range(r):
        if len(set(C[i]))!=s: return False
    for j in range(s):
        if len(set(C[i][j] for i in range(r)))!=r: return False
    pos={}
    for i in range(r):
        for j in range(s): pos.setdefault(C[i][j],[]).append((i,j))
    for c,L in pos.items():
        for (i,j),(k,l) in itertools.combinations(L,2):
            if C[i][l]!=C[k][j]: return False
    return True
def sign_system(C):
    """equations (bitmask over r*s vars, rhs) for consistent signing of colour matrix C"""
    r=len(C); s=len(C[0]); eqs=[]
    pos={}
    for i in range(r):
        for j in range(s): pos.setdefault(C[i][j],[]).append((i,j))
    seen=set()
    for c,L in pos.items():
        for (i,j),(k,l) in itertools.combinations(L,2):
            q=frozenset([(i,j),(k,l),(i,l),(k,j)])
            if q in seen: continue
            seen.add(q)
            m=0
            for (a,b) in q: m|=1<<(a*s+b)
            eqs.append((m,1))
    return eqs
def gf2_solve(eqs,nv):
    """returns solution int bitmask or None (inconsistent)."""
    piv={}  # pivot bit -> (mask,rhs)
    for m,b in eqs:
        while m:
            p=m.bit_length()-1
            if p in piv:
                pm,pb=piv[p]; m^=pm; b^=pb
            else:
                piv[p]=(m,b); break
        else:
            if b: return None
    # back substitute: free vars=0
    sol=0
    for p in sorted(piv):
        m,b=piv[p]
        rest=m&~(1<<p)
        v=b^(popc(rest&sol)&1)
        if v: sol|=1<<p
    return sol
def sign_matrix(C):
    """colour matrix (colours any hashable) -> signed integer matrix with colours relabelled 1..n, or None"""
    r=len(C); s=len(C[0])
    sol=gf2_solve(sign_system(C),r*s)
    if sol is None: return None
    lab={}
    for i in range(r):
        for j in range(s): lab.setdefault(C[i][j],len(lab)+1)
    return [[(-1 if (sol>>(i*s+j))&1 else 1)*lab[C[i][j]] for j in range(s)] for i in range(r)]
def graded(A,B): return [[a^b for b in B] for a in A]
def fO(x,y,n):
    X=[(x>>i)&1 for i in range(n)]; Y=[(y>>i)&1 for i in range(n)]
    v=0
    for i,j,k in itertools.combinations(range(n),3):
        v+=X[i]*X[j]*Y[k]+X[i]*Y[j]*X[k]+Y[i]*X[j]*X[k]
    for i in range(n):
        for j in range(i,n): v+=X[i]*Y[j]
    return v&1
def unsat_core_cols(C):
    """None if signable; else bitmask of columns involved in an inconsistent combination of sign equations."""
    r=len(C); s=len(C[0]); eqs=sign_system(C)
    piv={}
    for idx,(m,b) in enumerate(eqs):
        tag=1<<idx
        while m:
            p=m.bit_length()-1
            if p in piv:
                pm,pb,pt=piv[p]; m^=pm; b^=pb; tag^=pt
            else:
                piv[p]=(m,b,tag); break
        else:
            if b:
                cols=0; t=tag; k=0
                while t:
                    if t&1:
                        mm=eqs[k][0]
                        for v in range(r*s):
                            if (mm>>v)&1: cols|=1<<(v%s)
                    t>>=1; k+=1
                return cols
    return None
