import itertools, sys, random
n=int(sys.argv[1]); mx=int(sys.argv[2]); extra=int(sys.argv[3]) if len(sys.argv)>3 else 1; seed=int(sys.argv[4]) if len(sys.argv)>4 else 0
kmin=-(-n//mx); out=[]
def comps(n,k,mx):
    if k==0:
        if n==0: yield ()
        return
    for s in range(1,mx+1):
        if n-s<0: break
        if n-s>(k-1)*mx: continue
        for r in comps(n-s,k-1,mx): yield (s,)+r
for k in range(kmin,kmin+extra+1):
    L=list(comps(n,k,mx)); random.Random(seed).shuffle(L); out+=L
for c in out: print(','.join(map(str,c)))
