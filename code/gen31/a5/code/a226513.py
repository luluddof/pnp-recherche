import sys, json
sys.path.insert(0, sys.path[0])
import ps
from ps import *
from fractions import Fraction
from math import comb, factorial
N=40; ps.setN(N)
def stirling2(k,i):
    from sympy.functions.combinatorial.numbers import stirling
    return int(stirling(k,i))
ok=True
for n in range(0,8):
    T=[sum(stirling2(k,i)*factorial(i)*comb(n+i,i) for i in range(k+1)) for k in range(N)]
    K=one()
    for j in range(2*N,0,-1):
        a = (n+(j+1)//2) if j%2==1 else j
        K=inv(sub(one(), mul(mono(a,1),K)))
    ok = ok and K==T
    print(n, K==T, T[:6])
def data(a):
    return [int(x) for x in json.load(open('dl/%s/entry.json'%a))[0]['data'].split(',')]
for a,n in (('A226515',2),('A226738',3),('A226739',4),('A226740',5)):
    T=[sum(stirling2(k,i)*factorial(i)*comb(n+i,i) for i in range(k+1)) for k in range(N)]
    d=data(a); print(a, T[:len(d)]==d[:N])
