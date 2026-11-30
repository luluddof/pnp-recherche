from cycfam import evalw
def guessMC(a,b):
    # blue C_{2a-1} blow-up word for MC_a vs AP_b
    t=b//2; eps=2 if b%2 else 1; m=2*a-1
    w=[0,1]*(t-1)+[0]*eps
    for k in range(2,2*a-3):
        w+=[k]*((t+eps-1) if k%2==0 else (t-1))
    w+=[2*a-3,2*a-2]*(t-1)
    return w,m
if __name__=='__main__':
    import math, sys
    bad=0
    for a in range(3,9):
        for b in range(3,15):
            w,m=guessMC(a,b); L,mc=evalw(w,m,a,b)
            target=math.ceil((2*a-1)*(b-1)/2)-1
            ok = (len(w)==target and L<=b-1 and not mc)
            if not ok: bad+=1; print('FAIL a',a,'b',b,len(w),target,L,mc)
    print('failures',bad)
