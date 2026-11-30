import flint
from flint import fmpq_series as S, fmpq
N=60; flint.ctx.cap=N
one=S([1],prec=N); t=S([0,1],prec=N)
def egf_coeffs(f):
    c=f.coeffs(); c=c+[0]*(N-len(c)); out=[]; fac=1
    for i in range(N):
        out.append(c[i]*fac); fac*=i+1
    return out
def sfrac(alpha):  # alpha(i), i>=1
    K=one
    for i in range(2*N+2,0,-1):
        K=one/(one-alpha(i)*t*K)
    c=K.coeffs(); return c+[0]*(N-len(c))
def case(A,beta,s,shift):
    A=fmpq(A); beta=fmpq(beta); s=fmpq(s)
    base=A*one-(A-1)*(s*t).exp()
    f=(-beta*base.log()).exp()
    if shift: f=f*(beta*s*t).exp()
    return egf_coeffs(f)
def alph(A,beta,s,shift):
    A=fmpq(A); beta=fmpq(beta); s=fmpq(s)
    if not shift: return lambda i: s*(A-1)*(beta+(i+1)//2-1) if i%2 else s*A*(i//2)
    return lambda i: s*A*(beta+(i+1)//2-1) if i%2 else s*(A-1)*(i//2)
tests={
 'A346982':(4,fmpq(1,3),1,False,[1,1,5,41,477,7201,133685,2945881,75145677,2177900241,70687244965], lambda i: (3*((i+1)//2)-2) if i%2 else 4*(i//2)),
 'A365555':(7,fmpq(1,3),1,False,[1,2,18,274,5938,167122,5786418,237857874,11319677618,612109819602], lambda i: (6*((i+1)//2)-4) if i%2 else 7*(i//2)),
 'A162314':(2,1,2,True,[1,4,24,208,2400,34624,599424,12107008,279467520,7257355264], lambda i: 4*((i+1)//2) if i%2 else 2*(i//2)),
 'A004123':(3,1,1,False,[1,2,10,74,730,9002,133210,2299754,45375130,1007179562,24840104410], lambda i: 2*((i+1)//2) if i%2 else 3*(i//2)),
 'A276371':(2,fmpq(1,4),2,True,[1,1,3,19,177,2161,32643,587539,12273537,291853441,7782998883], lambda i: (4*((i+1)//2)-3) if i%2 else 2*(i//2)),
 'A352117':(2,fmpq(1,2),2,False,[1,1,5,37,377,4921,78365,1473277,31938737,784384561,21523937525], lambda i: (2*((i+1)//2)-1) if i%2 else 4*(i//2)),
}
for name,(A,beta,s,sh,data,bala) in tests.items():
    m=case(A,beta,s,sh)
    th=sfrac(alph(A,beta,s,sh)); bl=sfrac(bala)
    print(name, "egf==theorem S-frac:", m==th, " ==Bala's printed S-frac:", m==bl, " data:", [int(v) for v in m[:len(data)]]==data, "N=",N)
# A162314 printed general term 3n,2n
bad=sfrac(lambda i: 3*((i+1)//2) if i%2 else 2*(i//2))
print("A162314 with printed 3n,2n:", [int(v) for v in bad[:5]])
# A226513 rows n=0..5
for n in range(0,6):
    m=case(2,n+1,1,False); th=sfrac(lambda i,n=n: (n+(i+1)//2) if i%2 else 2*(i//2))
    print("A226513 row",n, m==th, [int(v) for v in m[:6]])
