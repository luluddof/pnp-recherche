import sys, json
sys.path.insert(0, sys.path[0])
import ps
from ps import *
N=40; ps.setN(N)
def data(a): return [int(v) for v in json.load(open(f'dl/{a}/entry.json'))[0]['data'].split(',')]
O=one()
# Bala's R: Z_j = 1 + x - (2j+1)^2 x/(1 - 4j(j+1) x / Z_{j+1})
Z=one()
for j in range(2*N,0,-1):
    Z = sub(add(O,mono(1,1)), mul(mono((2*j+1)**2,1), inv(sub(O, mul(mono(4*j*(j+1),1), inv(Z))))))
R=inv(Z)
A182 = shift(add(O, scal(2, mul(mono(1,1),R))),1)
d=data('A000182')
m=min(len(d),N-1); print('A000182', A182[1:m+1]==d[:m], m)
d=data('A024283'); A=mul(mono(1,1),R)
m=min(len(d),N); print('A024283', A[:m]==d[:m], m)
# classical S-fraction alpha_k = k(k+1)
S=one()
for k in range(2*N,0,-1): S=inv(sub(O,mul(mono(k*(k+1),1),S)))
d=data('A000182'); m=min(len(d),N); print('Stieltjes tangent S-fraction', S[:m]==d[:m], m)
# tangent numbers from tan' = 1 + tan^2 (exact), compare to S and to 1+2R
from fractions import Fraction
M=2*N+2
t=[Fraction(0)]*M  # tan coefficients
for n in range(M-1):
    # t' = 1 + t^2 : (n+1) t[n+1] = [n==0] + sum t[i]t[n-i]
    s=(1 if n==0 else 0)+sum(t[i]*t[n-i] for i in range(n+1))
    t[n+1]=s/(n+1)
from math import factorial
T=[int(t[2*n+1]*factorial(2*n+1)) for n in range(N)]
print('S==tangent (40 terms)', S==T, ' 1+2xR==S', add(O,scal(2,mul(mono(1,1),R)))==S)
