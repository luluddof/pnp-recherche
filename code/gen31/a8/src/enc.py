import numpy as np, time, sys
from snlib import *
def ctz_clo(S,n):
    lead0=np.zeros(len(S),dtype=np.int64); act=np.ones(len(S),bool)
    for i in range(n):
        act &= ((S>>U(i))&U(1))==0; lead0+=act
    tr1=np.zeros(len(S),dtype=np.int64); act=np.ones(len(S),bool)
    for i in range(n-1,-1,-1):
        act &= ((S>>U(i))&U(1))==1; tr1+=act
    return lead0,tr1
def window_cost(S,n):
    a,b=ctz_clo(S,n); w=np.maximum(n-a-b,0); return int((w*w).sum())
def permute_set(S,p,n):
    R=np.zeros_like(S)
    for i in range(n): R|=((S>>U(i))&U(1))<<U(p[i])
    return np.unique(R)
def optimize_window(S,n,sym=True,seed=0,iters=3):
    rng=np.random.default_rng(seed)
    # initial: sort channels by weight (number of ones), symmetric-compatible
    wts=np.array([int(((S>>U(i))&U(1)).sum()) for i in range(n)])
    best_p=None;best_c=None
    for it in range(iters):
        if sym:
            half=list(range(n//2))
            # each pair (c, n-1-c): put lighter one in top half
            key=[min(wts[c],wts[n-1-c])+rng.random()*0.5 for c in half]
            order=sorted(half,key=lambda c:key[c])
            p=[0]*n
            for pos,c in enumerate(order):
                top,bot=(c,n-1-c) if wts[c]<=wts[n-1-c] else (n-1-c,c)
                p[top]=pos; p[bot]=n-1-pos
        else:
            order=sorted(range(n),key=lambda c:wts[c]+rng.random()*0.5)
            p=[0]*n
            for pos,c in enumerate(order): p[c]=pos
        S2=permute_set(S,p,n); c=window_cost(S2,n)
        improved=True
        while improved:
            improved=False
            for a in rng.permutation(n):
                for b in rng.permutation(n):
                    if a>=b: continue
                    q=list(range(n)); q[a],q[b]=q[b],q[a]
                    if sym and a+b!=n-1:
                        q[n-1-a],q[n-1-b]=q[n-1-b],q[n-1-a]
                    S3=permute_set(S2,q,n); c3=window_cost(S3,n)
                    if c3<c:
                        c=c3;S2=S3;p=[q[x] for x in p];improved=True;break
                if improved: break
        if best_c is None or c<best_c: best_c=c;best_p=p
    return best_p,best_c

class Enc:
    def __init__(s,n,d,sym=True,last_layer_opts=True,fixlast=True):
        s.fixlast=fixlast and last_layer_opts; s.n=n;s.d=d;s.sym=sym;s.nv=0;s.cl=[]
        s.T=s.new(); s.cl.append([s.T]); s.F=-s.T
        s.g=[[[None]*n for _ in range(n)] for _ in range(d)]
        for k in range(d):
            for i in range(n):
                for j in range(i+1,n):
                    if sym:
                        si,sj=n-1-j,n-1-i
                        if (si,sj)<(i,j): s.g[k][i][j]=s.g[k][si][sj]; continue
                    s.g[k][i][j]=s.new()
        G=lambda k,a,b: s.g[k][min(a,b)][max(a,b)]
        s.G=G
        for k in range(d):
            for i in range(n):
                others=[j for j in range(n) if j!=i]
                for x in range(len(others)):
                    for y in range(x+1,len(others)):
                        a=G(k,i,others[x]); b=G(k,i,others[y])
                        if a!=b: s.cl.append([-a,-b])
        s.used=[[None]*n for _ in range(d)]
        for k in range(d):
            for i in range(n):
                if sym and n-1-i<i: s.used[k][i]=s.used[k][n-1-i]; continue
                u=s.new(); s.used[k][i]=u
                lits=[G(k,i,j) for j in range(n) if j!=i]
                s.cl.append([-u]+lits)
                for l in lits: s.cl.append([u,-l])
        s.od={}; s.ou={}
        if last_layer_opts:
            g=s.g; D=d-1
            for i in range(n):
                for j in range(i+2,n): s.cl.append([-g[D][i][j]])
            if d>=2:
                for i in range(n):
                    for j in range(i+4,n): s.cl.append([-g[D-1][i][j]])
                for i in range(n-3):
                    s.cl.append([-g[D-1][i][i+3],g[D][i][i+1]])
                    s.cl.append([-g[D-1][i][i+3],g[D][i+2][i+3]])
                for i in range(n-2):
                    s.cl.append([-g[D-1][i][i+2],g[D][i][i+1],g[D][i+1][i+2]])
            for i in range(n-1):
                s.cl.append([s.used[D][i],s.used[D][i+1]])
            if d>=2:
                u=s.used
                for i in range(n-2):
                    s.cl.append([-g[D][i][i+1],u[D][i+2],u[D-1][i],u[D-1][i+1]])
                    s.cl.append([-g[D][i+1][i+2],u[D][i],u[D-1][i+1],u[D-1][i+2]])
    def new(s):
        s.nv+=1; return s.nv
    def orvar(s,cache,key,lits):
        if not lits: return s.F
        if key in cache: return cache[key]
        v=s.new(); cache[key]=v
        s.cl.append([-v]+lits)
        for l in lits: s.cl.append([v,-l])
        return v
    def one_down(s,k,i,e):  # any comparator (i,l), i<l<=e
        return s.orvar(s.od,(k,i,e),[s.g[k][i][l] for l in range(i+1,e+1)])
    def one_up(s,k,b,i):    # any comparator (l,i), b<=l<i
        return s.orvar(s.ou,(k,b,i),[s.g[k][l][i] for l in range(b,i)])
    def add_output(s,x):
        """returns list of clauses for this binary output x (python int)"""
        n,d=s.n,s.d; cl=[]
        bits=[(x>>i)&1 for i in range(n)]
        b=0
        while b<n and bits[b]==0: b+=1
        e=n
        while e>0 and bits[e-1]==1: e-=1
        if b>=e: return cl
        ones=sum(bits); z=n-ones
        v=[None]*(d+1)
        v[0]={i:(s.T if bits[i] else s.F) for i in range(b,e)}
        for k in range(1,d):
            v[k]={}
            for i in range(b,e):
                if s.fixlast and k==d-1 and i<z-1: v[k][i]=s.F
                elif s.fixlast and k==d-1 and i>z: v[k][i]=s.T
                elif s.fixlast and d>=2 and k==d-2 and i<z-4: v[k][i]=s.F
                elif s.fixlast and d>=2 and k==d-2 and i>z+3: v[k][i]=s.T
                else: v[k][i]=s.new()
        v[d]={i:(s.F if i<z else s.T) for i in range(b,e)}
        g=s.g
        for k in range(d):
            for i in range(b,e):
                vi=v[k][i]; vn=v[k+1][i]
                cl.append([vi,s.one_up(k,b,i),-vn])
                for j in range(b,i):
                    a=g[k][j][i]; c=v[k][j]
                    cl.append([-a,vn,-c]); cl.append([-a,vn,-vi]); cl.append([-a,-vn,c,vi])
                cl.append([-vi,s.one_down(k,i,e-1),vn])
                for j in range(i+1,e):
                    a=g[k][i][j]; c=v[k][j]
                    cl.append([-a,-vn,vi]); cl.append([-a,-vn,c]); cl.append([-a,vn,-vi,-c])
        # simplify constants
        out=[]
        T=s.T
        for c in cl:
            if T in c: continue
            c2=[l for l in c if l!=-T]
            out.append(c2)
        return out
    def decode(s,model):
        m=set(l for l in model if l>0)
        layers=[]
        for k in range(s.d):
            lay=[]
            for i in range(s.n):
                for j in range(i+1,s.n):
                    if s.g[k][i][j] in m: lay.append((i,j))
            layers.append(lay)
        return layers
