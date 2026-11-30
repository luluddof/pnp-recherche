"""Independent exact checker for integer sums-of-squares formulas.
A formula of type [r,s,n] is a list M of r rows, each a list of s signed colours (+-k, k in 1..n), entry (i,j)=+-k
meaning z_k contains +-x_i y_j.  verify() expands sum_k z_k^2 symbolically (exact integer coefficient dictionary)
and compares with (x_1^2+..+x_r^2)(y_1^2+..+y_s^2).  It does NOT use any intercalate theory."""
from collections import defaultdict
def verify(M, n=None):
    r=len(M); s=len(M[0])
    z=defaultdict(dict)   # k -> {(i,j): coeff}
    for i in range(r):
        assert len(M[i])==s
        for j in range(s):
            v=M[i][j]; k=abs(v); c=1 if v>0 else -1
            if n is not None: assert 1<=k<=n, (i,j,v)
            z[k][(i,j)]=z[k].get((i,j),0)+c
    P=defaultdict(int)  # monomial key (i1,i2,j1,j2) with i1<=i2, and (j1,j2) ordered with the pairing kept: x_i1 x_i2 y_j1 y_j2
    for k,terms in z.items():
        it=list(terms.items())
        for (a,ca) in it:
            for (b,cb) in it:
                (i1,j1),(i2,j2)=a,b
                key=(min(i1,i2),max(i1,i2),min(j1,j2),max(j1,j2))
                P[key]+=ca*cb
    T=defaultdict(int)
    for i in range(r):
        for j in range(s): T[(i,i,j,j)]+=1
    keys=set(P)|set(T)
    bad=[k for k in keys if P[k]!=T[k]]
    return len(bad)==0, len(z), bad[:5]
if __name__=="__main__":
    M=[[1,2,3,4,5],[2,-1,4,-3,6],[3,-4,-1,2,7]]
    print(verify(M))
    M2=[[1,2,3,4,5],[2,-1,4,-3,6],[3,-4,-1,-2,7]]
    print(verify(M2))
