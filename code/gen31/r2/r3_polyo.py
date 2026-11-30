import flint, sys
from flint import fmpq_series as S
N=81; flint.ctx.cap=N
one=S([1],prec=N)
def mono(e): c=[0]*(e+1); c[e]=1; return S(c,prec=N)
def iszero(s): return all(c==0 for c in s.coeffs())
# DP over compositions: g[n][c] = weighted count of compositions of n with last part c
def compdp(w):
    g=[[0]*(N) for _ in range(N)]
    for n in range(1,N):
        g[n][n]=1
        for c in range(1,n):
            g[n][c]=sum(g[n-c][b]*w(b,c) for b in range(1,n-c+1))
    return [1]+[sum(g[n]) for n in range(1,N)]
H=compdp(lambda b,c:min(b,c))
A=compdp(lambda b,c:min(b,c)+1)
bf=dict()
for line in open('dl2/b006958.txt'):
    if line.strip() and not line.startswith('#'):
        i,v=line.split(); bf[int(i)]=int(v)
print("H vs b006958 n=1..80:", all(H[n]==bf[n] for n in range(1,N)))
bk=dict()
for line in open('dl2/b225114.txt'):
    if line.strip() and not line.startswith('#'):
        i,v=line.split(); bk[int(i)]=int(v)
print("A vs A225114 data n<=%d:"%max(bk), all(A[n]==bk[n] for n in bk))
# Hanna CF bottom-up, depth 2N+2
K=one
for i in range(2*N+2,0,-1):
    lam=mono((i+1)//2)
    K=one/(one-lam*K)
Hs=S([0]+H[1:],prec=N)
print("Hanna CF: K == 1+H:", iszero(K-one-Hs))
print("Kurkov: 1/(2-K) == A:", iszero(one/(2*one-K)-S(A,prec=N)))
# brute-force skew shapes with no empty rows/cols, n<=11
def brute(n):
    cnt=0
    def dfs(rows,cells):
        nonlocal cnt
        if cells==n:
            lam=[r[1] for r in rows]; mu=[r[0] for r in rows]
            if mu[-1]!=0: return
            cols=set()
            for a,b in rows: cols.update(range(a+1,b+1))
            if cols==set(range(1,lam[0]+1)): cnt+=1
            return
        pl,pm=(rows[-1][1],rows[-1][0]) if rows else (n+n, n+n)
        for lm in range(0,min(pl,n)+1):
            for mm in range(0,min(pm,lm-1)+1):
                if lm-mm+cells<=n: dfs(rows+[(mm,lm)],cells+lm-mm)
    if n==0: return 1
    dfs([],0); return cnt
print("brute:", [brute(n) for n in range(0,10)], A[:10])
qq=S([0,1],prec=N)
def qp(n):
    r=one
    for i in range(1,n+1): r=r*(one-qq**i)
    return r
def T(j,k):
    s=S([0],prec=N)
    for m in range(0,15):
        e=m*(m+1)//2+k*m
        if e>=N: break
        s+=(-1)**m*mono(e)/(qp(m)*qp(m+j))
    return s
print("K == T(0,1)/T(0,0):", iszero(K-T(0,1)/T(0,0)))
for j in range(0,4):
    for k in range(1,4):
        assert iszero(T(j,k)-T(j,k-1)-qq**k*T(j+1,k)) and iszero(T(j+1,k)-T(j,k)-qq**(j+1)*T(j+1,k+1))
print("(A),(B) ok j<4,k<4")
