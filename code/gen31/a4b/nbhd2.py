# delete k rows (mode row) or k columns (mode col) of graded reps, re-complete in all ways with <=28 colours.
import json, sys, time, itertools, random
from icore import *
reps=json.load(open(sys.argv[1])); mode=sys.argv[2]; k=int(sys.argv[3]); ntr=int(sys.argv[4])
random.seed(1); t0=time.time()
def canon_key(M): return tuple(tuple(r) for r in M)
for z,A,B in reps:
    G=[[a^b for b in B] for a in A]
    if mode=='row': G=transpose(G)   # work on columns of transposed
    r=len(G); s=len(G[0])
    subsets=list(itertools.combinations(range(s),k)); random.shuffle(subsets); subsets=subsets[:ntr]
    tot=sg=ng=0; maxlvl=0
    for D in subsets:
        H=[[G[i][j] for j in range(s) if j not in D] for i in range(r)]
        level=[H]
        for step in range(k):
            nxt=[]
            for M in level:
                for x in ext_cols(M,28):
                    # relabel new colours to fresh ints
                    used=set(c for row in M for c in row); nl={}
                    xx=[]
                    for c in x:
                        if isinstance(c,tuple):
                            if c not in nl:
                                f=1000+len(used)+len(nl)
                                nl[c]=f
                            xx.append(nl[c])
                        else: xx.append(c)
                    nxt.append([M[i]+[xx[i]] for i in range(r)])
            level=nxt; maxlvl=max(maxlvl,len(level))
        for M in level:
            tot+=1
            if signable(M):
                sg+=1
                g,dim=is_graded(M)
                if not g: ng+=1; print('NONGRADED!',M,flush=True)
    print(z,mode,k,'subsets',len(subsets),'completions',tot,'signable',sg,'nongraded',ng,'maxlevel',maxlvl,'t=%.1f'%(time.time()-t0),flush=True)
