# Kronecker structure of the singular pencil S0 + t S1 (15x15 symmetric) of extra quadrics
import sys
exec(open('vertex.py').read().split("# find a rational root")[0])
w=len(S[0])
def rk(A): return nmod_mat(A,p).rank()
print('rank S0',rk(S[0]),'rank S1',rk(S[1]),'rank generic',rk([[ (S[0][i][j]+12345*S[1][i][j])%p for j in range(w)] for i in range(w)]))
for eps in range(0,9):
    # unknowns y_0..y_eps (each in k^w); equations: S0 y_0 = 0, S0 y_j + S1 y_{j-1} = 0, S1 y_eps = 0
    nr=(eps+2)*w; nc=(eps+1)*w
    Mx=[[0]*nc for _ in range(nr)]
    for j in range(eps+2):
        for i in range(w):
            r=j*w+i
            if j<=eps:
                for c in range(w): Mx[r][j*w+c]=S[0][i][c]
            if j>=1:
                for c in range(w): Mx[r][(j-1)*w+c]=(Mx[r][(j-1)*w+c]+S[1][i][c])%p
    kd=nc-rk(Mx)
    print('eps',eps,'dim of degree-<=eps polynomial kernel solutions',kd)
    if kd>0: break
