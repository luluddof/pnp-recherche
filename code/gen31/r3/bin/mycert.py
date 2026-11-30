# Independent re-implementation (R3) of the lower-bound certificate, different extraction route:
#  F = common column space of the kernel pencil; N = skew 5x5 linear matrix with N f = 0 solved directly (70 unknowns);
#  Jacobian computed column-by-column from bilinearity E(P+e_k)-E(P); explicit Newton/Hensel lift to p^(2^L).
import sys, random, itertools
from flint import nmod_mat
seed=int(sys.argv[1]); p=int(sys.argv[2]); L=int(sys.argv[3]) if len(sys.argv)>3 else 3
rnd=random.Random(seed); nv=7; k=13
def mons(d): return [m for m in itertools.product(range(d+1),repeat=nv) if sum(m)==d]
MON={d:mons(d) for d in (1,2,3,4)}; MON[1]=[tuple(1 if y==x else 0 for y in range(nv)) for x in range(nv)]; IX={d:{m:i for i,m in enumerate(MON[d])} for d in MON}
def add(a,b): return tuple(x+y for x,y in zip(a,b))
def mul(P,Q,mod):
    R={}
    for a,ca in P.items():
        for b,cb in Q.items():
            m=add(a,b); R[m]=(R.get(m,0)+ca*cb)%mod
    return {m:c for m,c in R.items() if c}
def lin(terms,mod):
    R={}
    for s,P in terms:
        for m,c in P.items(): R[m]=(R.get(m,0)+s*c)%mod
    return {m:c for m,c in R.items() if c}
def ev(P,u,mod):
    s=0
    for m,c in P.items():
        v=c
        for x,e in zip(u,m): v=v*pow(x,e,mod)%mod
        s+=v
    return s%mod
def vec(P,d): 
    v=[0]*len(MON[d])
    for m,c in P.items(): v[IX[d][m]]=c
    return v
def null(rows,ncols):
    A=nmod_mat(rows,p); K,kd=A.nullspace(); return [[int(K[i,j]) for i in range(ncols)] for j in range(kd)]
def rank(rows): return nmod_mat(rows,p).rank() if rows else 0
U=[[rnd.randrange(1,p) for _ in range(nv)] for _ in range(k)]
W=[{m:c for m,c in zip(MON[2],v) if c} for v in null([[ev({m:1},u,p) for m in MON[2]] for u in U],len(MON[2]))]
w=len(W); assert w==15
pairs=[(i,j) for i in range(w) for j in range(i,w)]
cols=[vec(mul(W[i],W[j],p),4) for i,j in pairs]
K=null([list(r) for r in zip(*cols)],len(pairs)); print('ker mu mod p:',len(K))
def sym(v):  # bilinear-form matrix of sum v_ij w_i w_j (times 2)
    A=[[0]*w for _ in range(w)]
    for c,(i,j) in enumerate(pairs):
        if i==j: A[i][i]=2*v[c]%p
        else: A[i][j]=A[j][i]=v[c]
    return A
S=[sym(v) for v in K]
print('ranks of pencil members:',[rank([[ (S[0][i][j]+t*S[1][i][j])%p for j in range(w)] for i in range(w)]) for t in (0,1,2,12345)])
# column space intersection: F = vectors orthogonal to union of kernels (A symmetric => col space = ker^perp)
kers=[]
for t in (0,1,2,3,999):
    kers+=null([[ (S[0][i][j]+t*S[1][i][j])%p for j in range(w)] for i in range(w)],w)
Fc=null(kers,w); print('dim F:',len(Fc))
F=[lin([(c,q) for c,q in zip(v,W)],p) for v in Fc]
# solve skew N (entries N_ij, i<j, linear forms: 10*7=70 unknowns) with N f = 0
sk=[(i,j,x) for i in range(5) for j in range(i+1,5) for x in range(nv)]
rows={}
for c,(i,j,x) in enumerate(sk):
    for (r,col,s) in ((i,j,1),(j,i,-1)):   # N[r][col] += s * x_x  ; contributes to (N f)_r = sum_col N[r][col] f_col
        for m,cf in F[col].items():
            key=(r,add(MON[1][x],m)); rows.setdefault(key,[0]*70); rows[key][c]=(rows[key][c]+s*cf)%p
Ns=null(list(rows.values()),70); print('skew N with N f=0:',len(Ns))
cN=Ns[0]
def Nmat(cvec,u,mod):
    A=[[0]*5 for _ in range(5)]
    for c,(i,j,x) in enumerate(sk):
        A[i][j]=(A[i][j]+cvec[c]*u[x])%mod; A[j][i]=(A[j][i]-cvec[c]*u[x])%mod
    return A
print('ranks N(u_t):',sorted(set(rank(Nmat(cN,u,p)) for u in U)))
# m-space
def mval(mv,u,mod): return [sum(mv[r*nv+x]*u[x] for x in range(nv))%mod for r in range(5)]
rowsm=[]
for u in U:
    A=Nmat(cN,u,p)
    for i in range(5):
        rowsm.append([A[i][r]*u[x]%p for r in range(5) for x in range(nv)])
ms=null(rowsm,35); print('m-solutions:',len(ms))
# Pfaffian-free kappa: g = N^T m (quadrics), kappa = sum_j f'_j (.) g_j where f' = Pf(N). Compute Pf(N) symbolically.
def Npoly(cvec):
    A=[[{} for _ in range(5)] for _ in range(5)]
    for c,(i,j,x) in enumerate(sk):
        if cvec[c]%p:
            A[i][j]=lin([(1,A[i][j]),(cvec[c],{MON[1][x]:1})],p); A[j][i]=lin([(1,A[j][i]),(-cvec[c],{MON[1][x]:1})],p)
    return A
NP=Npoly(cN)
def pf4(a,b,c,d): return lin([(1,mul(NP[a][b],NP[c][d],p)),(-1,mul(NP[a][c],NP[b][d],p)),(1,mul(NP[a][d],NP[b][c],p))],p)
Pf=[lin([((-1)**i,pf4(*[j for j in range(5) if j!=i]))],p) for i in range(5)]
print('rank Pf:',rank([vec(f,2) for f in Pf]),'Pf at Z:',[ev(f,U[0],p) for f in Pf],'F at Z:',[ev(f,U[0],p) for f in F]); print('N Pf == 0:',all(lin([(1,mul(NP[i][j],Pf[j],p)) for j in range(5)],p)=={} for i in range(5)),
      ' rank(Pf+F)=',rank([vec(f,2) for f in Pf+F]))
pairs2=[(i,j) for i in range(len(MON[2])) for j in range(i,len(MON[2]))]; ip2={pr:c for c,pr in enumerate(pairs2)}
def kappa(mv):
    mp=[{MON[1][x]:mv[r*nv+x] for x in range(nv) if mv[r*nv+x]} for r in range(5)]
    g=[lin([(1,mul(NP[i][j],mp[i],p)) for i in range(5)],p) for j in range(5)]
    assert all(ev(q,u,p)==0 for q in g for u in U)
    assert lin([(1,mul(Pf[j],g[j],p)) for j in range(5)],p)=={}
    v=[0]*len(pairs2)
    for f,q in zip(Pf,g):
        for a,ca in f.items():
            for b,cb in q.items():
                ia,ib=IX[2][a],IX[2][b]; key=(min(ia,ib),max(ia,ib)); v[ip2[key]]=(v[ip2[key]]+ca*cb)%p
    return v
kap=[kappa(v) for v in ms]; print('rank kappa(m-space):',rank(kap))
# kernel vectors in S^2(S_2) coordinates for comparison: K (in S^2 W) -> S^2(S_2)
def lift(v):
    out=[0]*len(pairs2)
    for c,(i,j) in enumerate(pairs):
        if v[c]==0: continue
        for a,ca in W[i].items():
            for b,cb in W[j].items():
                ia,ib=IX[2][a],IX[2][b]; key=(min(ia,ib),max(ia,ib)); out[ip2[key]]=(out[ip2[key]]+v[c]*ca*cb)%p
    return out
Kl=[lift(v) for v in K]
print('span(kappa) == ker mu:',rank(kap)==2 and rank(kap+Kl)==2)
# choose m1,m2
best=None
for a in range(len(ms)):
    for b in range(a+1,len(ms)):
        if rank([kap[a],kap[b]])==2 and all(rank([mval(ms[a],u,p),mval(ms[b],u,p)])==2 for u in U): best=(a,b);break
    if best:break
m1,m2=ms[best[0]],ms[best[1]]
X0=list(cN)+list(m1)+list(m2)   # 140 variables
def Efun(X,mod):
    c=X[:70]; out=[]
    for u in U:
        A=Nmat(c,u,mod)
        for a in range(2):
            mv=mval(X[70+35*a:105+35*a],u,mod)
            out+= [sum(A[i][r]*mv[r] for r in range(5))%mod for i in range(5)]
    return out
E0=Efun(X0,p); print('E(P)==0:',not any(E0))
J=[[0]*140 for _ in range(130)]
for kk in range(140):
    Xk=list(X0); Xk[kk]=(Xk[kk]+1)%p; Ek=Efun(Xk,p)
    for r in range(130): J[r][kk]=(Ek[r]-E0[r])%p
print('Jacobian rank (130x140):',rank(J),' block ranks:',[rank(J[10*t:10*t+10]) for t in range(13)])
# also jacobian w.r.t. u to confirm full rank w.r.t. all vars is 91 too
sel=[]
okC=True
for t,u in enumerate(U):
    ch=[]
    for r in range(10):
        if rank([J[10*t+q] for q in ch+[r]])==len(ch)+1: ch.append(r)
    rest=[r for r in range(10) if r not in ch]
    a=mval(m1,u,p); b=mval(m2,u,p)
    co=lambda rel,r: (a[r] if r<5 else 0) if rel==0 else ((0 if r<5 else b[r-5]) if rel==1 else (b[r] if r<5 else a[r-5]))
    okC &= len(ch)==7 and rank([[co(rel,r)%p for r in rest] for rel in range(3)])==3
    sel+=[10*t+r for r in ch]
Js=[J[r] for r in sel]; print('selected 91 rows rank:',rank(Js),' 3x3 forcing minors invertible:',okC)
# --- explicit Newton (Hensel) lift of (c,m) with u fixed, modulo p^(2^L) ---
piv=[]; 
for kk in range(140):
    if rank([[Js[r][q] for q in piv+[kk]] for r in range(91)])==len(piv)+1: piv.append(kk)
    if len(piv)==91: break
B=[[Js[r][q] for q in piv] for r in range(91)]
Binv=nmod_mat(B,p).inv()
X=[x%p for x in X0]; mod=p
for it in range(L):
    mod2=mod*mod
    # Newton step mod mod2 using inverse mod p iterated (B^{-1} mod p lifted via Newton on the inverse is overkill: do linear Hensel steps)
    for _ in range(2):
        E=Efun(X,mod2); Es=[E[r] for r in sel]
        assert all(e%mod==0 for e in Es)
        # solve B d = -Es/mod (mod p) and update X_piv += mod*d ; repeat to gain one p-power at a time
        cur=mod
        while cur<mod2:
            E=Efun(X,mod2); Es=[E[r] for r in sel]
            if all(e%mod2==0 for e in Es): break
            assert all(e%cur==0 for e in Es)
            rhs=[(-(e//cur))%p for e in Es]
            d=[int(sum(int(Binv[i,j])*rhs[j] for j in range(91))%p) for i in range(91)]
            for i,q in enumerate(piv): X[q]=(X[q]+cur*d[i])%mod2
            cur*=p
    mod=mod2
Ef=Efun(X,mod)
print(f'Hensel lift mod p^{2**L}: selected eqs vanish: {all(Ef[r]==0 for r in sel)}; ALL 130 eqs vanish: {not any(Ef)}')
# structure: tangent space at c of {c : rank M_c(u_t) <= 2 for all t}  (V5's through Z, times GL5-orbit 25)
rows=[]
for u in U:
    A=Nmat(cN,u,p); kb=null(A,5); assert len(kb)==3
    for i in range(3):
        for j in range(i+1,3):
            row=[0]*70
            for c,(a_,b_,x) in enumerate(sk):
                row[c]=(u[x]*(kb[i][a_]*kb[j][b_]-kb[i][b_]*kb[j][a_]))%p
            rows.append(row)
rc=rank(rows); print('tangent dim of {c: rank M_c(u_t)<=2}:',70-rc,' => V5 family through Z has tangent dim',70-rc-25)
print('fibre tangent dim at P (c,m):',140-rank(J))
