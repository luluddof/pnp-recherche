import sys, json
sys.path.insert(0, sys.path[0])
import ps
from ps import *
import sympy as sp
N=30; ps.setN(N); O=one()
d=[int(v) for v in json.load(open('dl/A028362/entry.json'))[0]['data'].split(',')]
m=[1]
for n in range(1,N): m.append(m[-1]*(1+2**n))
K=one()
for i in range(2*N,0,-1):
    k=(i+1)//2
    a = 2**(k-1)*(2**k+1) if i%2 else 2**k*(2**k-1)
    K=inv(sub(O,mul(mono(a,1),K)))
L=min(len(d)-1,N)
print('A028362 CF == prod(1+2^i)', K==m, ' data', m[:L]==d[1:L+1], L)
q=sp.symbols('q')
def qb(n,k,Q):
    return sp.prod([(1-Q**(n-i))/(1-Q**(i+1)) for i in range(k)])
ok=all(sp.simplify(sum(qb(n,k,q**2)*q**k for k in range(n+1)) - sp.prod([1+q**i for i in range(1,n+1)]))==0 for n in range(0,8))
print('Rogers-Szego identity n<=7:', ok)
# symbolic q: CF with alpha(2k-1)=q^(k-1)(q^k+1), alpha(2k)=q^k(q^k-1) gives (-q;q)_n for n<=6
x=sp.symbols('x'); M=7
v=sp.Integer(1)
for i in range(2*M,0,-1):
    k=(i+1)//2
    a = q**(k-1)*(q**k+1) if i%2 else q**k*(q**k-1)
    v=1-a*x/v
ser=sp.series(1/v,x,0,M).removeO()
print('symbolic q:', all(sp.expand(ser.coeff(x,n)-sp.prod([1+q**i for i in range(1,n+1)]))==0 for n in range(M)))
