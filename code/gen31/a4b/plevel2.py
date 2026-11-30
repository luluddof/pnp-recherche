# P(s) check: enumerate ALL graded signed (10,s,<=28) in Z_2^5 (0 in A, 0 in B, (A+B) ∩ Z = empty for the 3 GL-orbits Z of
# 4-subsets of nonzero vectors -- covers every graded (10,s,<=28) with d=5, d=5 forced for 11<=s<=15, see notes),
# and test every one-column extension with <=28 colours: signable? graded?
# usage: plevel.py s Ztype
import sys, time
from icore import signable, is_graded, ext_cols, is_intercalate
r=int(sys.argv[1]); s=int(sys.argv[2]); zt=sys.argv[3]; dirn=sys.argv[4]
PK,PKK=(map(int,sys.argv[5].split('/')) if len(sys.argv)>5 else (0,1))
N=32
Z={'R4':[1,2,4,8],'R3a':[1,2,4,3],'R3b':[1,2,4,7]}[zt]
Zm=0
for z in Z: Zm|=1<<z
def trans(mask,t):
    m=0; x=mask
    while x:
        lb=x&-x; e=lb.bit_length()-1; m|=1<<(e^t); x^=lb
    return m
ALLOWED=[x for x in range(1,N) if x not in Z]
class GF2:
    __slots__=('piv',)
    def __init__(S,piv=None): S.piv=dict(piv) if piv else {}
    def add(S,m,b):
        piv=S.piv
        while m:
            p=m.bit_length()-1; q=piv.get(p)
            if q is None: piv[p]=(m,b); return True
            m^=q[0]; b^=q[1]
        return b==0
def signable_B(A,F):
    idxA={a:t for t,a in enumerate(A)}
    var=lambda a,bp: 1<<(bp*r+idxA[a])
    Fl=[f for f in F if f!=0]; out=[]
    def rec(B,start,sy):
        if len(B)==s: out.append(list(B)); return
        need=s-len(B)
        for t in range(start,len(Fl)-need+1):
            b=Fl[t]; bp=len(B); S2=GF2(sy.piv); ok=True
            for bp2,b2 in enumerate(B):
                d=b^b2
                for a in A:
                    a2=a^d
                    if a2>a and a2 in idxA:
                        if not S2.add(var(a,bp)|var(a2,bp2)|var(a,bp2)|var(a2,bp),1): ok=False; break
                if not ok: break
            if ok:
                B.append(b); rec(B,t+1,S2); B.pop()
    rec([0],0,GF2()); return out
t0=time.time(); nA=0; tot=0; stats={}; bad=0; seen=set()
def recA(A,start,U):
    global nA,tot,bad
    if bin(U).count('1')>N-s: return
    if len(A)==r:
        nA+=1
        F=[y for y in range(N) if not (U>>y)&1]
        for B in signable_B(A,F):
            tot+=1
            C=[[a^b for b in B] for a in A]
            ncol=len(set(c for rw in C for c in rw))
            exts=ext_cols(C,28) if dirn=="col" else ext_cols([list(c) for c in zip(*C)],28)
            ns=ng=0
            for x in exts:
                M=[C[i]+[x[i]] for i in range(r)] if dirn=="col" else C+[list(x)]
                if signable(M):
                    ns+=1
                    if not is_graded(M)[0]:
                        ng+=1; bad+=1
                        if bad<=5: print('NONGRADED signable extension:',A,B,x,flush=True)
            key=(ncol,len(exts),ns,ng)
            stats[key]=stats.get(key,0)+1
        return
    for t in range(start,len(ALLOWED)):
        if len(A)==1 and t%PKK!=PK: continue
        x=ALLOWED[t]
        recA(A+[x],t+1,U|trans(Zm,x))
recA([0],0,Zm)
print('r',r,'s',s,dirn,zt,'part %d/%d'%(PK,PKK),'A-cands',nA,'graded signable (A,B)',tot,'NONGRADED signable ext total',bad,
      'stats{(ncol,#ext,#signable ext,#nongraded signable ext):count}',dict(sorted(stats.items())),'time %.1f'%(time.time()-t0),flush=True)
