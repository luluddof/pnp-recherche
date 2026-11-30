import flint
from flint import fmpq_series as S
D=26
ctx=flint.fmpz_mpoly_ctx.get(('y','z'),'lex')
y,z=ctx.gens()
def tr(p): return ctx.from_dict({e:c for e,c in p.to_dict().items() if sum(e)<=D})
W=ctx.from_dict({})
sub=y+z+y*z
for it in range(D+2):
    Wn=tr(z+z*(W.compose(y,sub)-W))
    if Wn==W: break
    W=Wn
print("iterations",it)
d=W.to_dict()
a=[int(d.get((n,2),0)) for n in range(0,D-1)]
print(a)
data=[0,1,3,9,32,132,623,3314,19628,128126,914005,7074517,59050739,528741491,5055414317,51406084221,553946196892,6305737560455,75610546284387,952559077043183,12579235034203780,173759983171005721,2505751777457313815,37657189917162605826]
# offset?
print("match data (offset 0):", a[:len(data)]==data[:len(a)], len(a))
# Bala (1),(2) and general [z^m]
N=60; flint.ctx.cap=N
one=S([1],prec=N); x=S([0,1],prec=N); q=1/(one+x)
def gm(m):
    s=S([0],prec=N); u=one
    for n in range(N+2):
        b=1
        for i in range(m): b=b*(n+1-i)//(i+1)
        s+=b*q**(n+1)*u; u=u*(one-q**(n+1))
    return s
s1=S([0],prec=N); u=one
for n in range(N+2):
    s1+=n*u; u=u*(one-q**(n+1))
A2=gm(2)
print("(1)==(2):", all(c==0 for c in (s1-A2).coeffs()))
c2=[int(c) for c in A2.coeffs()]
print("(2) vs Khamis:", c2[:len(a)]==a)
for m in range(1,6):
    cm=[int(c) for c in gm(m).coeffs()]
    wm=[int(d.get((n,m),0)) for n in range(0,D-m+1)]
    print("m=",m, cm[:len(wm)]==wm, len(wm))
