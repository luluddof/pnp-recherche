import sympy as sp, json
x,t=sp.symbols('x t')
D='dl'
def data(a): return [int(v) for v in json.load(open(f'{D}/{a}/entry.json'))[0]['data'].split(',')]
# A204021
rows=[[1]]
for n in range(1,12):
    M=sp.Matrix(n,n,lambda i,j: min(2*i+1,2*j+1))
    p=sp.Poly((M-x*sp.eye(n)).det(),x)
    rows.append([p.coeff_monomial(x**k) for k in range(n+1)])
flat=[c for r in rows for c in r]
d=data('A204021')
G=sp.series(t*(1-x-x**2*t)/(1-2*t*(1-x)+t**2*x**2),t,0,12).removeO()
ok=all(sp.expand(G.coeff(t,n)-sum(c*x**k for k,c in enumerate(rows[n])))==0 for n in range(1,12))
print('A204021 data', flat[:len(d)]==d[:len(flat)], 'conj', ok)
# A320591: prod (1 + x^k/(1+x)^k) vs (1/2) sum x^(n(n-1)/2)(1+x)^n/prod((1+x)^k - x^k)
N=30
P=sp.prod([(1+x**k/(1+x)**k) for k in range(1,N)])
S=sp.Rational(1,2)*sum(x**(n*(n-1)//2)*(1+x)**n/sp.prod([((1+x)**k-x**k) for k in range(1,n+1)]) for n in range(0,10))
s1=sp.series(P,x,0,N).removeO(); s2=sp.series(S,x,0,N).removeO()
print('A320591', sp.expand(s1-s2)==0, [s1.coeff(x,i) for i in range(12)]==data('A320591')[:12])
# A090238
F=sum(sp.factorial(n)*x**n for n in range(0,12))
G=sp.series(1/(1+t-t*F),x,0,10).removeO()
d=data('A090238'); flat=[]
for n in range(0,10):
    c=sp.expand(G.coeff(x,n)) if n>0 else sp.expand(G.subs(x,0))
    flat+= [sp.Poly(c,t).coeff_monomial(t**k) for k in range(n+1)]
print('A090238', flat[:len(d)]==d[:len(flat)])
