from apdp import longest_ap
from mcdp import has_red_MC
def evalw(w,m,a,b):
    n=len(w)
    blue=lambda i,j:(w[i]-w[j])%m in (0,1,m-1)
    return longest_ap(n,blue), has_red_MC(n,lambda i,j: not blue(i,j),a)
def guess(a,t):
    m=2*a-1
    w=[0,1]*(t-1)+[0,0]
    for k in range(2,2*a-3):
        w+=[k]*((t+1) if k%2==0 else (t-1))
    w+=[2*a-3,2*a-2]*(t-1)
    return w,m
if __name__=='__main__':
    for a in (3,4,5,6):
        for t in (2,3,4,5):
            w,m=guess(a,t); L,mc=evalw(w,m,a,2*t+1)
            print('a',a,'t',t,'n',len(w),'target',(2*a-1)*t-1,'longestAP',L,'<=',2*t,'redMC_a',mc)
