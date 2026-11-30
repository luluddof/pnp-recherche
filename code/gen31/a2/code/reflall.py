# reflective (reversal-invariant up to C_m automorphism) family for MC_a vs AP_b and AP^r_b; DP verification
import math, sys
from reflfam3 import ev, gen
def left_odd(t):
    s=[]; pat=[0,0,1,1]
    while len(s)<2*t-1: s.append(pat[len(s)%4])
    return s[::-1]
def wordR(a,b):
    t=b//2; m=2*a-1
    if b%2: L=left_odd(t); ms=1
    else: L=gen([0,1],2*t-2); ms=0
    R=[m-1-x for x in L][::-1]; mid=[]
    for k in range(2,2*a-3): mid+=[k]*((t+ms) if k%2==0 else (t-1))
    return L+mid+R,m
if __name__=='__main__':
    A=int(sys.argv[1]); B=int(sys.argv[2]); bad=0
    for a in range(3,A+1):
        for b in range(3,B+1):
            w,m=wordR(a,b); r=ev(w,m,a); target=math.floor((a-0.5)*(b-1))-1
            ok=len(w)==target and r[0]<=b-1 and r[1]<=b-1 and not r[2]
            if not ok: bad+=1; print('FAIL',a,b,len(w),target,r)
    print('reflective family failures',bad)
