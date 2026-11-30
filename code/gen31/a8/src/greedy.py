import sys, pickle, time, hashlib
import numpy as np
def sig(S,n):
    cs=sorted(int(((S>>U(i))&U(1)).sum()) for i in range(n))
    pc=np.zeros(len(S),dtype=np.int64)
    for i in range(n): pc+=((S>>U(i))&U(1)).astype(np.int64)
    return (len(S),tuple(cs),tuple(np.bincount(pc,minlength=n+1)))
from snlib import *
def has_inverse(S,i,j):
    return bool(np.any(((S>>U(i))&U(1)) & ~((S>>U(j))&U(1))))
def extend_layer(n,L,S,K=32,seed=0,score=None,allowed=None):
    if score is None: score=lambda S1:len(S1)
    states=[((),S)]
    best_final=[]
    for step in range(n//2):
        cand={}
        for comps,S0 in states:
            used=set(c for p in comps for c in p)
            for i in range(n):
                if i in used: continue
                for j in range(i+1,n):
                    if j in used: continue
                    mi,mj=n-1-j,n-1-i
                    if (mi,mj)!=(i,j) and (mi in used or mj in used or mi in (i,j) or mj in (i,j)): continue
                    if (mi,mj)<(i,j) and (mi,mj)!=(i,j): continue  # canonical: pick lower rep
                    if allowed is not None and not allowed(i,j): continue
                    if not has_inverse(S0,i,j): continue
                    S1=apply_comp(S0,i,j)
                    newc=[(i,j)]
                    if (mi,mj)!=(i,j):
                        S1=apply_comp(S1,mi,mj); newc.append((mi,mj))
                    S1=np.unique(S1)
                    key=hashlib.sha1(S1.tobytes()).hexdigest()
                    if key in cand: continue
                    cand[key]=(tuple(sorted(comps+tuple(newc))),S1)
        if not cand: break
        # keep also old states (P_i union Q_{i+1})
        allst=list(cand.values())+states
        allst.sort(key=lambda t:score(t[1]))
        seen=set(); states=[]
        for c,s in allst:
            k=sig(s,n)
            if k in seen: continue
            seen.add(k); states.append((c,s))
            if len(states)>=K: break
        print(step,len(cand),[score(s) for c,s in states[:8]],flush=True)
    return states
if __name__=="__main__":
    pass

def inv_stats(S,n):
    inv=np.zeros(len(S),dtype=np.int64); ones=np.zeros(len(S),dtype=np.int64)
    for i in range(n):
        b=((S>>U(i))&U(1)).astype(np.int64)
        inv+= (1-b)*ones; ones+=b
    return inv
def score_maxinv(n):
    def f(S):
        inv=inv_stats(S,n); return (int(inv.max()),len(S))
    return f
def score_suminv(n):
    def f(S):
        inv=inv_stats(S,n); return (int(inv.sum()),)
    return f
