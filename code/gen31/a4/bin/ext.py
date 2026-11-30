# Column extension: given an intercalate colour matrix C (r x s), list all colour columns x (length r) such that
# [C | x] is intercalate using only colours already in C (no new colour) -- or allowing up to `newmax` new colours.
import sys; sys.path.insert(0,'.')
from core import sign_matrix, is_intercalate
def extensions(C, newmax=0):
    r=len(C); s=len(C[0])
    cols=set(v for row in C for v in row)
    where=[{C[i][j]:j for j in range(s)} for i in range(r)]
    out=[]
    x=[None]*r
    newlabels=[('new',t) for t in range(newmax)]
    def consistent_assign(i,c,stack):
        # assign x[i]=c and propagate; return False on conflict
        todo=[(i,c)]
        while todo:
            i,c=todo.pop()
            if x[i] is not None:
                if x[i]!=c: return False
                continue
            if c in where[i]: return False
            if any(x[k]==c for k in range(r) if k!=i): return False
            x[i]=c; stack.append(i)
            for k in range(r):
                if k!=i and c in where[k]:
                    j=where[k][c]; todo.append((k,C[i][j]))
                    # (i,new)=(k,j) same colour => (i,j)=(k,new)
        return True
    def rec():
        i=next((k for k in range(r) if x[k] is None),None)
        if i is None: out.append(list(x)); return
        used=set(v for v in x if v is not None)
        cands=[c for c in cols if c not in where[i] and c not in used]
        # new colours: only the first unused new label (symmetry)
        nl=[l for l in newlabels if l not in used]
        if nl: cands.append(nl[0])
        for c in cands:
            st=[]
            if consistent_assign(i,c,st): rec()
            for k in st: x[k]=None
    rec()
    return out
def extend_signed(C, newmax=0):
    res=[]
    for x in extensions(C,newmax):
        C2=[C[i]+[x[i]] for i in range(len(C))]
        assert is_intercalate(C2)
        res.append((x, sign_matrix(C2) is not None))
    return res
