import math
from reflfam import left, ev
def wordMC(a,t):
    m=2*a-1
    L=left(t); R=[m-1-x for x in L][::-1]
    mid=[]
    for k in range(2,2*a-3): mid+=[k]*((t+1) if k%2==0 else (t-1))
    return L+mid+R, m
if __name__=='__main__':
    bad=0
    for a in range(3,8):
        for t in range(2,8):
            w,m=wordMC(a,t); r=ev(w,m,a); b=2*t+1
            ok= len(w)==math.floor((a-0.5)*(b-1))-1 and r[0]<=b-1 and r[1]<=b-1 and not r[2]
            if not ok: bad+=1; print('FAIL',a,t,len(w),r)
    print('failures',bad)
