# For pairs of global ids with identical CNF sha256: show where their fixed Q7 edge sets differ (edge directions).
import sys,numpy as np
sys.argv=['x','dry','/dev/null']  # reuse two_drat.py module-level loading only
exec(open('two_drat.py').read().split('# ---------------- run bookkeeping')[0])
pairs=[((69,0,1,2627180),(81,0,1,2748499)),((9,4,1,2186542),(17,4,1,2186544)),((3,2,1,600227),(17,2,1,1061125)),((102,5,0,3187199),(106,5,0,3217919))]
for pr in pairs:
    vals=[]
    for ai,k,c,hi in pr:
        x=R[ai]; kk=[i for i in range(6) if i!=k]
        def phi(v,c): return sum(((v>>i)&1)<<kk[i] for i in range(5))|(((v>>5)&1)<<6)|(c<<k)
        valA=np.zeros(N7,dtype=np.int8)
        for e,(u,v) in enumerate(E6):
            if x[e]: valA[idx7[(u,v)]]=1
        mapH=np.array([idx7[tuple(sorted((phi(u,c),phi(v,c))))] for (u,v) in E6])
        hval=np.zeros(N7,dtype=np.int8); hval[mapH[L[hi]==1]]=1
        vals.append(np.maximum(valA,hval))
    d=np.nonzero(vals[0]!=vals[1])[0]
    print(pr,'#diff fixed edges',len(d),'directions',sorted(set(dir7[d].tolist())),'endpoints',[E7[e] for e in d][:8])
