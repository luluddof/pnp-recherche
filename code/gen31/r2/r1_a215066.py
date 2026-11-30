import flint
from flint import fmpq_series as S, fmpq
N=45; flint.ctx.cap=N
t=S([0,1],prec=N); one=S([1],prec=N)
E=t.exp()
D=S([0],prec=N); term=one
for n in range(N+2):
    D+=term; term=term*(E**(2*n+1)-one)
B=S([0],prec=N); term=one; Ei=(-t).exp()
for n in range(2*N+4):
    B+= term if n%2==0 else -term
    term=term*(one+(-1)**(n+1)*Ei**(n+1))
d=(D-B).coeffs()
print("diff zero:", all(c==0 for c in d), len(d))
fac=1; a=[]
for i,c in enumerate(D.coeffs()):
    a.append(int(c*fac)); fac*=i+1
print(a[:16])
data=[1,1,7,127,4315,235831,18911467,2091412807,305035062955,56729101908151,13102338649018027,3679320979659518887,1234515698986458346795,487763952468349266962071,224150079034073231822617387,118541831524545132821950527367]
print(a[:16]==data)
