# Ordered Ramsey SAT encodings. Colour var x(i,j) TRUE = RED. Vertices 0..n-1.
# red forbidden: ('K',a) complete graph, ('MC',a) monotone cycle; blue forbidden: AP_b (alternating path)
import itertools, time, sys
from pysat.solvers import Solver
from pysat.formula import CNF

class Enc:
    def __init__(s, n):
        s.n=n; s.nv=0; s.cls=[]; s.x={}
        for i,j in itertools.combinations(range(n),2):
            s.nv+=1; s.x[(i,j)]=s.nv
    def new(s):
        s.nv+=1; return s.nv
    def X(s,i,j):
        return s.x[(min(i,j),max(i,j))]

def add_red_K(e,a):
    for S in itertools.combinations(range(e.n),a):
        e.cls.append([-e.X(u,v) for u,v in itertools.combinations(S,2)])

def add_red_MC(e,a):
    n=e.n
    if a==3: return add_red_K(e,3)
    # Y[m][(s,t)]: red monotone path with m vertices from s to t
    Y={2:{(s,t):e.X(s,t) for s,t in itertools.combinations(range(n),2)}}
    for m in range(3,a):
        Y[m]={}
        for s,t in itertools.combinations(range(n),2):
            if t-s < m-1: continue
            Y[m][(s,t)]=e.new()
        for (s,t),v in Y[m-1].items():
            for t2 in range(t+1,n):
                if (s,t2) in Y[m]:
                    e.cls.append([-v,-e.X(t,t2),Y[m][(s,t2)]])
    # forbid Y_{a-1}(s,t) & red(t,t2) & red(s,t2)
    for (s,t),v in Y[a-1].items():
        for t2 in range(t+1,n):
            e.cls.append([-v,-e.X(t,t2),-e.X(s,t2)])

def add_blue_AP(e,b):
    n=e.n
    if b==2:
        for i,j in itertools.combinations(range(n),2): e.cls.append([e.X(i,j)])
        return
    # state (l,r,side): innermost left l, innermost right r, last vertex = l (side 0) or r (side 1)
    Z={2:{}}
    for l,r in itertools.combinations(range(n),2):
        v=e.new(); Z[2][(l,r,1)]=v; e.cls.append([e.X(l,r),v])  # blue(l,r) -> Z
    for m in range(3,b+1):
        Z[m]={}
        last = (m==b)
        for (l,r,sd),v in Z[m-1].items():
            if sd==1:   # last at r, next is new left l2 with l<l2<r
                for l2 in range(l+1,r):
                    if last: e.cls.append([-v,e.X(l2,r)])
                    else:
                        k=(l2,r,0)
                        if k not in Z[m]: Z[m][k]=e.new()
                        e.cls.append([-v,e.X(l2,r),Z[m][k]])
            else:       # last at l, next is new right r2 with l<r2<r
                for r2 in range(l+1,r):
                    if last: e.cls.append([-v,e.X(l,r2)])
                    else:
                        k=(l,r2,1)
                        if k not in Z[m]: Z[m][k]=e.new()
                        e.cls.append([-v,e.X(l,r2),Z[m][k]])

def build(n,red,b):
    e=Enc(n)
    if red[0]=='K': add_red_K(e,red[1])
    else: add_red_MC(e,red[1])
    add_blue_AP(e,b)
    return e

def solve(n,red,b,solver='cadical195',extra=(),assume=()):
    e=build(n,red,b)
    with Solver(name=solver,bootstrap_with=e.cls+list(extra)) as s:
        t=time.time(); r=s.solve(assumptions=list(assume)); dt=time.time()-t
        col=None
        if r:
            M=set(l for l in s.get_model() if l>0)
            col={k:(1 if v in M else 0) for k,v in e.x.items()}   # 1=red
        return r,dt,col

def show(col,n):
    rows=[]
    for i in range(n):
        rows.append(''.join('.' if i==j else ('R' if col[(min(i,j),max(i,j))] else 'b') for j in range(n)))
    return '\n'.join(rows)
