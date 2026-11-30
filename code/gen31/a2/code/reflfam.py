from apdp import longest_ap
from mcdp import has_red_MC
def left(t):
    s=[]
    pat=[0,0,1,1]
    while len(s)<2*t-1: s.append(pat[len(s)%4])
    return s[::-1]
def word(t):
    L=left(t); R=[4-x for x in L][::-1]
    return L+[2]*(t+1)+R
def ev(w,m,a):
    n=len(w); bl=lambda i,j:(w[i]-w[j])%m in (0,1,m-1); wr=w[::-1]
    return longest_ap(n,bl), longest_ap(n,lambda i,j:(wr[i]-wr[j])%m in (0,1,m-1)), has_red_MC(n,lambda i,j: not bl(i,j),a)
for t in range(2,11):
    w=word(t); print(t,len(w),5*t-1,''.join('ABCDE'[x] for x in w), ev(w,5,3),'need<=',2*t)
