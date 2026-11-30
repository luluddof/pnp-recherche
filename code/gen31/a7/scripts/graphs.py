import itertools
def gf(q):
    # returns (elements, add, mul) for q in {prime, 4, 8, 9}
    ps={2:None,3:None,5:None,7:None,11:None,13:None}
    if q in ps:
        return list(range(q)), (lambda a,b:(a+b)%q), (lambda a,b:(a*b)%q)
    if q==8:  # GF(2)[x]/(x^3+x+1), elements as ints bit-poly
        def mul(a,b):
            r=0
            for i in range(3):
                if b>>i&1: r^=a<<i
            for i in (4,3):
                if r>>i&1: r^=0b1011<<(i-3)
            return r
        return list(range(8)),(lambda a,b:a^b),mul
    if q==4:
        def mul(a,b):
            r=0
            for i in range(2):
                if b>>i&1: r^=a<<i
            if r>>2&1: r^=0b111
            return r
        return list(range(4)),(lambda a,b:a^b),mul
    raise ValueError(q)
def er(q):
    F,add,mul=gf(q)
    pts=[]
    for v in itertools.product(F,repeat=3):
        if v==(0,0,0): continue
        # normalized: first nonzero coord = 1
        fn=[c for c in v if c!=0][0]
        if fn==1: pts.append(v)
    def dot(a,b):
        s=0
        for x,y in zip(a,b): s=add(s,mul(x,y))
        return s
    n=len(pts); adj=[set() for _ in range(n)]
    for i in range(n):
        for j in range(i+1,n):
            if dot(pts[i],pts[j])==0: adj[i].add(j); adj[j].add(i)
    absol=[i for i in range(n) if dot(pts[i],pts[i])==0]
    return adj,absol
def hs():
    V=[('P',h,j) for h in range(5) for j in range(5)]+[('Q',i,j) for i in range(5) for j in range(5)]
    idx={v:k for k,v in enumerate(V)}; adj=[set() for _ in V]
    def e(a,b): adj[idx[a]].add(idx[b]); adj[idx[b]].add(idx[a])
    for h in range(5):
        for j in range(5):
            e(('P',h,j),('P',h,(j+1)%5)); e(('Q',h,j),('Q',h,(j+2)%5))
            for i in range(5): e(('P',h,j),('Q',i,(h*i+j)%5))
    return adj
def check(adj, vs=None):
    """independent checker: returns (n, min deg, max deg, has_C4)"""
    vs=sorted(range(len(adj))) if vs is None else sorted(vs)
    S=set(vs); A={v:adj[v]&S for v in vs}
    degs=[len(A[v]) for v in vs]
    c4=False
    for a,b in itertools.combinations(vs,2):
        if len(A[a]&A[b])>=2: c4=True; break
    return len(vs),min(degs),max(degs),c4
if __name__=='__main__':
    for q in (4,5,7,8):
        a,ab=er(q); print('ER',q,check(a),'absolute',len(ab))
    h=hs(); print('HS',check(h), 'srg mu/lambda', {len(h[x]&h[y]) for x in range(50) for y in range(x+1,50) if y in h[x]}, {len(h[x]&h[y]) for x in range(50) for y in range(x+1,50) if y not in h[x]})
