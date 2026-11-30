# exactlb + Lemma-W rules. F5 counts (a,b,c,d,e).
import sys
from exactlb import refute, comps, parse
R=[parse(q) for q in '123|456,125|346,134|256,13|2456,14|2356'.split(',')]
def h0(s,rho,n):  # H0 proven for s maps with threshold rho
    if s==1: return 2*rho<n          # Lemma S
    return (s*s+s+1)*rho<n           # Section 5
def wrule(c,n):
    a,b,cc,d,e=c
    if (h0(a,a+b,n) or h0(b,a+b,n)) and cc+d+e<n: return 'W1'
    if (h0(b,b+cc,n) or h0(cc,b+cc,n)) and a+d+e<n: return 'W2'
    return None
if __name__=='__main__':
    n=int(sys.argv[1])
    for k in range(5,n):
        surv=[]
        for c in comps(k,5):
            if min(c)==0: continue
            if wrule(c,n): continue
            if refute(R,c,n) is None: surv.append(c)
        print('n=%d k=%d survivors:'%(n,k),surv[:8],len(surv),flush=True)
        if surv: break
    else: print('n=%d: all k<=n-1 refuted => Rrk_F5 = n'%n)
