# direct (non-SAT) enumeration of graded (A,B) in Z_2^5: 0 in A, 0 in B, |A|=r, |B|=s, Z ∩ (A+B) = ∅, |A+B|<=n, signable.
# usage: enum2.py r s n Ztype
import sys, itertools, time
sys.path.insert(0,'.')
from core import *; from ext import extensions
r,s,n=map(int,sys.argv[1:4]); zt=sys.argv[4]
Z={'R4':[1,2,4,8],'R3a':[1,2,4,3],'R3b':[1,2,4,7]}[zt]
N=32; t0=time.time()
Amasks=[]
def plus(x): 
    m=0
    for z in Z: m|=1<<(x^z)
    return m
PZ=[plus(x) for x in range(N)]
cnt=0; stats={}; nA=0
def recA(A,last,U):
    global nA
    if bin(U).count('1')>N-s: return
    if len(A)==r:
        nA+=1; doB(A,U); return
    for x in range(last+1,N):
        if x in Z: continue
        recA(A+[x],x,U|PZ[x])
def doB(A,U):
    global cnt
    F=[x for x in range(1,N) if not (U>>x)&1]
    PX=[0]*N
    for x in range(N):
        m=0
        for a in A: m|=1<<(a^x)
        PX[x]=m
    cores=[]   # bitmasks over Z_2^5 elements (columns) of unsignable column sets
    for rest in itertools.combinations(F,s-1):
        B=[0]+list(rest)
        bm=0
        for b in B: bm|=1<<b
        if any(cm&bm==cm for cm in cores): continue
        m=0
        for b in B: m|=PX[b]
        if bin(m).count('1')>n: continue
        S=set(a^b for a in A for b in B)
        C=graded(A,B)
        cc=unsat_core_cols(C)
        if cc is not None:
            cm=0
            for j in range(len(B)):
                if (cc>>j)&1: cm|=1<<B[j]
            cores.append(cm); continue
        cnt+=1
        key=(len(S),len(extensions(C,0)),len(extensions(C,1)))
        stats[key]=stats.get(key,0)+1
recA([0],0,PZ[0])
print(zt,'A-candidates',nA,'signable (A,B):',cnt,'stats',stats,'time %.1f'%(time.time()-t0),flush=True)
