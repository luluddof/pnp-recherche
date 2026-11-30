import math, itertools
from apdp import longest_ap
from mcdp import has_red_MC
def ev(w,m,a):
    n=len(w); bl=lambda i,j:(w[i]-w[j])%m in (0,1,m-1); wr=w[::-1]
    return longest_ap(n,bl), longest_ap(n,lambda i,j:(wr[i]-wr[j])%m in (0,1,m-1)), has_red_MC(n,lambda i,j: not bl(i,j),a)
def gen(pat,length):
    s=[pat[i%len(pat)] for i in range(length)]; return s[::-1]
pats={'0011':[0,0,1,1],'0110':[0,1,1,0],'01':[0,1],'10':[1,0],'1100':[1,1,0,0],'1001':[1,0,0,1]}
def word(a,t,pat,ms):
    m=2*a-1; L=gen(pats[pat],2*t-2); R=[m-1-x for x in L][::-1]
    mid=[]
    for k in range(2,2*a-3): mid+=[k]*((t+ms) if k%2==0 else (t-1))
    return L+mid+R,m
if __name__=="__main__":
     for pat in pats:
      for ms in (0,):
        res=[]
        for a in (3,4,5):
            for t in (2,3,4,5,6):
                b=2*t; w,m=word(a,t,pat,ms); r=ev(w,m,a)
                target=math.floor((a-0.5)*(b-1))-1
                res.append(len(w)==target and r[0]<=b-1 and r[1]<=b-1 and not r[2])
        print(pat,ms,all(res),sum(res),len(res))
    