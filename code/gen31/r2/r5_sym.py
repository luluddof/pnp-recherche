import sympy as sp
r,s,m,x,X=sp.symbols('r s m x X')
K=7
f=(r+1-r*sp.exp(s*x))**(-m/s)
ser=sp.series(f,x,0,K).removeO()
mom=[sp.simplify(ser.coeff(x,k)*sp.factorial(k)) for k in range(K)]
# S-fraction
def alpha(i):
    k=(i+1)//2
    return r*(m+(k-1)*s) if i%2 else s*(r+1)*(i//2)
T=sp.Integer(1)
for i in range(2*K,0,-1):
    T=1/(1-alpha(i)*X*T)
cf=sp.series(T,X,0,K).removeO()
print(all(sp.simplify(sp.expand(cf.coeff(X,k)-mom[k]))==0 for k in range(K)))
# case II generic: exp(beta*s*x)*(A-(A-1)exp(sx))^-beta
A,b=sp.symbols('A b')
g=sp.exp(b*s*x)*(A-(A-1)*sp.exp(s*x))**(-b)
ser=sp.series(g,x,0,K).removeO()
mom=[sp.expand(ser.coeff(x,k)*sp.factorial(k)) for k in range(K)]
def al2(i):
    k=(i+1)//2
    return s*A*(b+k-1) if i%2 else s*(A-1)*(i//2)
T=sp.Integer(1)
for i in range(2*K,0,-1):
    T=1/(1-al2(i)*X*T)
cf=sp.series(T,X,0,K).removeO()
print(all(sp.simplify(sp.expand(cf.coeff(X,k)-mom[k]))==0 for k in range(K)))
