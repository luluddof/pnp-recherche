# G31-A4b core utilities (independent of A4's core.py)
import itertools

def is_intercalate(C):
    r=len(C); s=len(C[0])
    if any(len(set(row))!=s for row in C): return False
    if any(len(set(C[i][j] for i in range(r)))!=r for j in range(s)): return False
    for i,k in itertools.combinations(range(r),2):
        for j,l in itertools.combinations(range(s),2):
            if (C[i][j]==C[k][l]) != (C[i][l]==C[k][j]): return False
    return True

def quads(C):
    r=len(C); s=len(C[0])
    return [(i,k,j,l) for i,k in itertools.combinations(range(r),2) for j,l in itertools.combinations(range(s),2)
            if C[i][j]==C[k][l]]

def _reduce(v,piv):
    while v:
        p=v.bit_length()-1
        q=piv.get(p)
        if q is None: return v
        v^=q
    return v

def _canon(v,piv):
    out=0
    while v:
        p=v.bit_length()-1
        q=piv.get(p)
        if q is None: out|=1<<p; v^=1<<p
        else: v^=q
    return out

def is_graded(C):
    """universal Z_2-grading: F_2^{rows+cols}/R, R spanned by e_i+e_k+f_j+f_l over intercalate quadrangles.
    graded iff distinct colours get distinct classes. returns (graded, dim of quotient)"""
    r=len(C); s=len(C[0]); piv={}
    for (i,k,j,l) in quads(C):
        v=(1<<i)|(1<<k)|(1<<(r+j))|(1<<(r+l))
        v=_reduce(v,piv)
        if v: piv[v.bit_length()-1]=v
    rep={}
    for i in range(r):
        for j in range(s):
            rep.setdefault(C[i][j],(1<<i)|(1<<(r+j)))
    cls=set(_canon(v,piv) for v in rep.values())
    return len(cls)==len(rep), r+s-len(piv)

def signable(C):
    """GF(2) solvability of sign equations: product of signs over each intercalate quadrangle = -1."""
    r=len(C); s=len(C[0]); piv={}
    for (i,k,j,l) in quads(C):
        m=(1<<(i*s+j))|(1<<(k*s+l))|(1<<(i*s+l))|(1<<(k*s+j)); b=1
        while m:
            p=m.bit_length()-1
            q=piv.get(p)
            if q is None: piv[p]=(m,b); break
            m^=q[0]; b^=q[1]
        else:
            if b: return False
    return True

def signs(C):
    """return a signed integer matrix (colours relabelled 1..n) or None"""
    r=len(C); s=len(C[0]); eqs=[]
    for (i,k,j,l) in quads(C):
        eqs.append(((1<<(i*s+j))|(1<<(k*s+l))|(1<<(i*s+l))|(1<<(k*s+j)),1))
    piv={}
    for m,b in eqs:
        while m:
            p=m.bit_length()-1
            if p in piv: m^=piv[p][0]; b^=piv[p][1]
            else: piv[p]=(m,b); break
        else:
            if b: return None
    sol=0
    for p in sorted(piv):
        m,b=piv[p]; rest=m&~(1<<p)
        if (bin(rest&sol).count('1')+b)&1: sol|=1<<p
    lab={}
    for i in range(r):
        for j in range(s): lab.setdefault(C[i][j],len(lab)+1)
    return [[(-1 if (sol>>(i*s+j))&1 else 1)*lab[C[i][j]] for j in range(s)] for i in range(r)]

def ext_cols(C, maxcol):
    """all new columns x (len r) s.t. [C|x] intercalate with <= maxcol colours total. new colours labelled ('n',t)."""
    r=len(C); where=[{c:j for j,c in enumerate(rw)} for rw in C]
    allc=set(c for rw in C for c in rw); newmax=maxcol-len(allc)
    x=[None]*r; out=[]
    def assign(i,c,st):
        todo=[(i,c)]
        while todo:
            i,c=todo.pop()
            if x[i] is not None:
                if x[i]!=c: return False
                continue
            if c in where[i] or c in x: return False
            x[i]=c; st.append(i)
            for k in range(r):
                if k!=i:
                    l=where[k].get(c)
                    if l is not None: todo.append((k,C[i][l]))
        return True
    def rec():
        free=[i for i in range(r) if x[i] is None]
        if not free: out.append(list(x)); return
        i=free[0]
        used=set(v for v in x if v is not None)
        cands=[c for c in allc if c not in where[i] and c not in used]
        nused=sum(1 for v in used if isinstance(v,tuple))
        if nused<newmax: cands.append(('n',nused))
        for c in cands:
            st=[]
            if assign(i,c,st): rec()
            for k in st: x[k]=None
    rec(); return out

def transpose(C): return [list(col) for col in zip(*C)]
