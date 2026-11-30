# v2: moves T1, T3' (partial slicing), T6 (Lemma-X slice of a 3-part). Memo on exact key.
import sys, itertools
sys.setrecursionlimit(100000)
from moves import set_partitions, norm, finer, restrict, maximal, fmt
USE_T6 = True
USE_T7 = True
memo={}
def merge(Q,i,j):
    bi=[b for b in Q if i in b or j in b]
    rest=[b for b in Q if not(i in b or j in b)]
    m=frozenset().union(*bi)-{j}
    return norm(rest+[m])
USE_T8=True
def prove(G,P,R,free=True):
    G=frozenset(G); R=maximal(R)
    key=(G,P,R,free)
    if key in memo: return memo[key]
    memo[key]=None
    res=None
    if len(P)==1: res='base'
    psing={next(iter(b)) for b in P if len(b)==1}
    if res is None:
        for Q in R:
            if any(len(b)==1 and next(iter(b)) not in psing for b in Q):
                R2=R-{Q}
                if not R2: res='T1-empty'; break
                sub=prove(G,P,R2,False)
                if sub: res='T1(%s)->%s'%(fmt(Q),sub)
                break   # T1 is always safe to apply; if it fails after removal, original fails too? (no: keep trying others)
    if res is None and USE_T7 and all(len(b)==2 for b in P):
        pairs=[sorted(b) for b in P]; s_=len(pairs)
        for bits in itertools.product([0,1],repeat=s_-1):
            X={p[0] if bt==0 else p[1] for p,bt in zip(pairs,(0,)+bits)}
            e=max(sum(min(len(K&X),len(K-X)) for K in Q) for Q in R)
            if e<=s_-1: res='T7(X=%s,e=%d)'%(''.join(map(str,sorted(X))),e); break
    if res is None and USE_T6:
        for J in P:
            if len(J)!=3: continue
            P2=norm([b for b in P if b!=J])
            nonfatal=[]; ok=True
            for Q in R:
                Q2=restrict(Q,J)
                fatal = (not P2) or finer(P2,Q2) or all(len(b)==1 for b in P2)
                if fatal:
                    if not any(b<=J and len(b)<=2 for b in Q): ok=False; break
                else: nonfatal.append(Q2)
            if not ok: continue
            if not nonfatal: res='T6(%s)-empty'%''.join(map(str,sorted(J))); break
            sub=prove(G-J,P2,frozenset(nonfatal),free)
            if sub: res='T6(%s)->%s'%(''.join(map(str,sorted(J))),sub); break
    if res is None:
        Gl=sorted(G)
        for k in range(1,len(Gl)):
            for S in itertools.combinations(Gl,k):
                S=frozenset(S)
                P2=restrict(P,S)
                if all(len(b)==1 for b in P2): continue
                R2=frozenset(restrict(Q,S) for Q in R)
                if any(finer(P2,Q2) for Q2 in R2): continue
                sub=prove(G-S,P2,R2,free)
                if sub: res='S%s->%s'%(''.join(map(str,sorted(S))),sub); break
            if res: break
    if res is None and free and USE_T8:
        Gl=sorted(G)
        for i,j in itertools.combinations(Gl,2):
            P2=merge(P,i,j); R2=frozenset(merge(Q,i,j) for Q in R)
            if len(P2)==1 and any(len(Q2)==1 for Q2 in R2): continue
            if any(finer(P2,Q2) for Q2 in R2): continue
            sub=prove(G-{j},P2,R2,True)
            if sub: res='M%d~%d->%s'%(i,j,sub); break
    memo[key]=res
    return res
def canonP(P,d):
    return tuple(sorted(len(b) for b in P))
if __name__=='__main__':
    dmax=int(sys.argv[1]); USE_T6 = (sys.argv[2]=='1') if len(sys.argv)>2 else True
    for d in range(int(sys.argv[3]) if len(sys.argv)>3 else 2,dmax+1):
        G=frozenset(range(1,d+1))
        parts=[norm(p) for p in set_partitions(G)]
        seen=set(); nfail=0; ntot=0
        for P in parts:
            k=canonP(P,d)
            if k in seen: continue
            seen.add(k)
            Rm=frozenset(Q for Q in parts if not finer(P,Q))
            if not Rm: continue
            Rm=maximal(Rm); ntot+=1
            r=prove(G,P,Rm)
            if not r: nfail+=1
            print(d,fmt(P),'|R_max|=%d'%len(Rm),'OK' if r else 'FAIL', (r or '')[:120], flush=True)
        print('d=%d: %d P-types, %d fail'%(d,ntot,nfail), flush=True)
