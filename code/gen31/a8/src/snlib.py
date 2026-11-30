import numpy as np
U=np.uint32
def apply_comp(S,i,j):
    """comparator min->i, max->j (i<j) on set of bitvectors (bit k = channel k)"""
    a=(S>>U(i))&U(1); b=(S>>U(j))&U(1)
    mask=U(((1<<i)|(1<<j)) ^ 0xFFFFFFFF)
    return (S & mask) | ((a&b)<<U(i)) | ((a|b)<<U(j))
def apply_layers(S,L,uniq=True):
    for layer in L:
        for i,j in layer:
            S=apply_comp(S,min(i,j),max(i,j))
        if uniq: S=np.unique(S)
    return S
def all_inputs(n):
    return np.arange(1<<n,dtype=np.uint32)
def vv16():
    L=[]
    for b in [1,2,4,8]:
        L.append([(i,i|b) for i in range(16) if not i&b])
    L.append([(1,2),(4,8),(3,12),(5,10),(6,9),(7,11),(13,14)])
    return L
def outputs(n,L):
    return apply_layers(all_inputs(n),L)
def is_sym_net(n,L):
    for layer in L:
        s=set(tuple(sorted(c)) for c in layer)
        for i,j in s:
            if (n-1-j,n-1-i) not in s: return False
    return True
def stack_sym(nA,LA,SA,nB,LB,SB):
    """A outer (top half / bottom half), B in middle"""
    pa=[i if i<nA//2 else i+nB for i in range(nA)]
    pb=[i+nA//2 for i in range(nB)]
    n=nA+nB
    L=[]
    for k in range(max(len(LA),len(LB))):
        lay=[]
        if k<len(LA): lay+= [(pa[i],pa[j]) for i,j in LA[k]]
        if k<len(LB): lay+= [(pb[i],pb[j]) for i,j in LB[k]]
        L.append(lay)
    def perm(S,p,m):
        R=np.zeros_like(S)
        for i in range(m):
            R|=((S>>U(i))&U(1))<<U(p[i])
        return R
    A=perm(SA,pa,nA); B=perm(SB,pb,nB)
    S=(A[:,None]|B[None,:]).ravel()
    return n,L,np.unique(S)
def is_sorted_vec(S,n):
    # sorted (0s top i.e. low channels, 1s at high channels): bits form 1...10...0 pattern from top bit: S = ~0 << k within n bits
    full=U((1<<n)-1) if n<32 else U(0xFFFFFFFF)
    # x sorted iff x == full & ~(lowbits) where x+lowbit... check: x | (x-1)... simpler: (x ^ full) +1 is power of two or x==0
    y=(S^full)&full
    return (y & (y+U(1)))==0
def revcomp(S,n):
    R=np.zeros_like(S)
    for i in range(n):
        R|=(((S>>U(i))&U(1))^U(1))<<U(n-1-i)
    return R
def half_by_symmetry(S,n):
    R=revcomp(S,n)
    assert np.isin(R,S).all(), 'set not closed under reflection-complement'
    return np.unique(np.minimum(S,R))
