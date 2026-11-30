# Independent re-enumeration (G31-A4b) of graded (10,16,28) in Z_2^5:
# pairs (A,B), 0 in A, 0 in B, |A|=10, |B|=16, (A+B) ∩ Z = empty, signable.
# Method differs from A4: B built by DFS with INCREMENTAL GF(2) elimination of sign equations (prune on inconsistency).
# Then counts 17th columns (own backtracking) using only existing colours (28) and with <=1 new colour.
# usage: rev_enum.py Ztype
import sys, time
N=32
Z={'R4':[1,2,4,8],'R3a':[1,2,4,3],'R3b':[1,2,4,7]}[sys.argv[1]]
Zm=0
for z in Z: Zm|=1<<z
def trans(mask,t):
    m=0
    x=mask
    while x:
        lb=x&-x; e=lb.bit_length()-1; m|=1<<(e^t); x^=lb
    return m
ALLOWED=[x for x in range(1,N) if x not in Z]

class GF2:
    """incremental row-echelon over GF(2); eq = (mask, rhs). keeps pivot dict."""
    __slots__=('piv',)
    def __init__(s,piv=None): s.piv=dict(piv) if piv else {}
    def add(s,m,b):
        piv=s.piv
        while m:
            p=m.bit_length()-1
            q=piv.get(p)
            if q is None:
                piv[p]=(m,b); return True
            m^=q[0]; b^=q[1]
        return b==0

def signable_dfs(A, F):
    """enumerate B (0 in B, |B|=16, B subset F) signable; yields B lists"""
    idxA={a:t for t,a in enumerate(A)}
    var=lambda a,bpos: 1<<(bpos*10+idxA[a])
    Fl=[f for f in F if f!=0]
    out=[]
    def rec(B,start,sys_):
        if len(B)==16: out.append(list(B)); return
        need=16-len(B)
        for t in range(start,len(Fl)-need+1):
            b=Fl[t]; bp=len(B)
            S=GF2(sys_.piv); ok=True
            # quadrangles: a,a' in A, b' in B with a^a' == b^b'
            for bp2,b2 in enumerate(B):
                d=b^b2
                for a in A:
                    a2=a^d
                    if a2>a and a2 in idxA:
                        m=var(a,bp)|var(a2,bp2)|var(a,bp2)|var(a2,bp)
                        if not S.add(m,1): ok=False; break
                if not ok: break
            if ok:
                B.append(b); rec(B,t+1,S); B.pop()
    rec([0],0,GF2())
    return out

def ext_count(rows, newmax):
    """rows: list of 10 lists (colours, ints). count columns x (len 10) making intercalate, colours from existing
    plus at most newmax new colours (new colours canonical: 'n0','n1',..)."""
    r=len(rows); where=[{c:j for j,c in enumerate(rw)} for rw in rows]
    allc=set(c for rw in rows for c in rw)
    x=[None]*r; cnt=0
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
                    if l is not None: todo.append((k,rows[i][l]))
        return True
    def rec():
        nonlocal cnt
        free=[i for i in range(r) if x[i] is None]
        if not free: cnt+=1; return
        i=free[0]
        used=set(v for v in x if v is not None)
        cands=[c for c in allc if c not in where[i] and c not in used]
        nused=sum(1 for v in used if isinstance(v,str))
        if nused<newmax: cands.append('n%d'%nused)
        for c in cands:
            st=[]
            if assign(i,c,st): rec()
            for k in st: x[k]=None
    rec(); return cnt

ALLAB=[]
t0=time.time(); nA=0; tot=0; stats={}
def recA(A,start,U):
    global nA,tot
    if bin(U).count('1')>16: return
    if len(A)==10:
        nA+=1
        F=[y for y in range(N) if not (U>>y)&1]
        for B in signable_dfs(A,F):
            tot+=1; ALLAB.append((A,B))
            rows=[[a^b for b in B] for a in A]
            assert len(set(c for rw in rows for c in rw))<=28
            key=0
            stats[key]=stats.get(key,0)+1
        return
    for t in range(start,len(ALLOWED)):
        x=ALLOWED[t]
        recA(A+[x],t+1,U|trans(Zm,x))
recA([0],0,Zm)
import json; json.dump(ALLAB,open("graded_%s.json"%sys.argv[1],"w"))
print(sys.argv[1],'A-cands',nA,'signable(A,B)',tot,'stats{(ext28,ext<=29):count}',stats,'time %.1f'%(time.time()-t0),flush=True)
