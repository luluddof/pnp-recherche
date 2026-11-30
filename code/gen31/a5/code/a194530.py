import sympy as sp
q=sp.symbols('q')
def u(k): return sp.prod([(1-q**j) for j in range(1,k+1)])
def H(k): return sum(q**j/(1-q**j) for j in range(1,k+1))
d=0
for k in range(0,7):
    # d_{k+1} = d_k - u_k (H_k - k - 1)
    d = sp.factor(sp.simplify(d - u(k)*(H(k)-k-1)))
    print(k+1, d, '   / u_k =', sp.factor(sp.simplify(d/u(k))))
