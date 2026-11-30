import sympy as sp, re
x,t=sp.symbols('x t')
def data(a):
    s=''.join(re.findall(r'%[STU] '+a+r' (\S+)',open('dl/%s.txt'%a).read()))
    return [int(v) for v in s.split(',') if v]
K=8
for a,f,low in [('A079641',(2-sp.exp(t))**(-x),1),('A195204',sp.exp(x*t)*(2-sp.exp(t))**(-x),1),('A195205',sp.exp(x*t)*(3-2*sp.exp(t))**(-x),1)]:
    ser=sp.series(f,t,0,K).removeO()
    rows=[]
    for n in range(1,K):
        p=sp.Poly(sp.expand(ser.coeff(t,n)*sp.factorial(n)),x)
        rows+= [int(p.coeff_monomial(x**k)) for k in range(low,n+1)]
    d=data(a)
    print(a, rows[:len(d)]==d[:len(rows)], min(len(d),len(rows)))
