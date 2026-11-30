# minimal exact truncated power series (integer / Fraction coefficients), length N
N = 200

def setN(n):
    global N
    N = n

def one():
    s = [0]*N; s[0] = 1; return s

def mono(c, e):
    s = [0]*N
    if 0 <= e < N: s[e] = c
    return s

def add(a, b): return [x+y for x, y in zip(a, b)]
def sub(a, b): return [x-y for x, y in zip(a, b)]
def scal(c, a): return [c*x for x in a]

def mul(a, b):
    r = [0]*N
    ia = [i for i in range(N) if a[i]]
    for i in ia:
        ai = a[i]
        for j in range(N-i):
            if b[j]: r[i+j] += ai*b[j]
    return r

def shift(a, e):
    # multiply by x^e (e>=0)
    return [0]*e + a[:N-e] if e < N else [0]*N

def inv(a):
    from fractions import Fraction
    a0 = a[0] if a[0] in (1, -1) else Fraction(a[0])
    i0 = 1/a0 if a0 not in (1, -1) else a0
    r = [0]*N; r[0] = i0
    for n in range(1, N):
        s = 0
        for k in range(1, n+1):
            if a[k]: s += a[k]*r[n-k]
        r[n] = -s*i0
    return r

def div_1m(a, c, e):
    """a / (1 - c x^e), e>=1"""
    r = a[:]
    for i in range(e, N): r[i] += c*r[i-e]
    return r

def mul_1m(a, c, e):
    """a * (1 - c x^e)"""
    r = a[:]
    for i in range(N-1, e-1, -1): r[i] -= c*a[i-e]
    return r

def poly(d):
    s = [0]*N
    for e, c in d.items():
        if 0 <= e < N: s[e] += c
    return s
