# neighbourhood exploration: delete one row (or column) of a graded (10,16,28), enumerate all re-completions with <=28 colours,
# test signability & gradedness of each completion.
import json, sys, time
from icore import *
reps=json.load(open(sys.argv[1]))
t0=time.time()
for z,A,B in reps:
    G=[[a^b for b in B] for a in A]
    for mode in ['row','col']:
        tot=0; sg=0; ng=0
        rng=range(10) if mode=='row' else range(16)
        for d in rng:
            if mode=='row':
                H=[G[i] for i in range(10) if i!=d]; T=transpose(H)
                exts=ext_cols(T,28)
                mats=[transpose([T[j]+[x[j]] for j in range(16)]) for x in exts]
            else:
                H=[[G[i][j] for j in range(16) if j!=d] for i in range(10)]
                exts=ext_cols(H,28)
                mats=[[H[i]+[x[i]] for i in range(10)] for x in exts]
            for M in mats:
                assert is_intercalate(M)
                tot+=1
                if signable(M):
                    sg+=1
                    g,dim=is_graded(M)
                    if not g:
                        ng+=1; print('NONGRADED!',M,flush=True)
        print(z,mode,'completions',tot,'signable',sg,'nongraded',ng,'t=%.1f'%(time.time()-t0),flush=True)
