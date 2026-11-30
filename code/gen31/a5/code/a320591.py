import sys, json
sys.path.insert(0, sys.path[0])
import ps
from ps import *
from fractions import Fraction
from math import comb
N=60; ps.setN(N); O=one()
def data(a): return [int(v) for v in json.load(open(f'dl/{a}/entry.json'))[0]['data'].split(',')]
q = mul(mono(1,1), div_1m(one(),-1,1))  # x/(1+x)
def pw(a,k):
    r=one()
    for _ in range(k): r=mul(r,a)
    return r
P=one()
for k in range(1,N): P=mul(P, add(O, pw(q,k)))
opx=[comb(1,i) if i<=1 else 0 for i in range(N)]
S=[0]*N; den=one()
for n in range(0,N):
    if n>0: den=mul(den, sub(pw(opx,n), mono(1,n)))
    e=n*(n-1)//2
    if e>=N: break
    S=add(S, mul(mul(mono(1,e), pw(opx,n)), inv(den)))
S=[Fraction(v,2) for v in S]
d=data('A320591'); m=min(len(d),N)
print('A320591', S==P, P[:m]==d[:m], m)
