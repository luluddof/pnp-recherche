import math, json
from chk import *
print('ordered table-9 claims (a=MC,b=AP): R>=n+1')
for a,b,old in [(5,9,34),(6,8,38),(7,7,37),(8,6,37),(8,7,42),(9,5,33),(9,6,37),(10,5,34)]:
    w,m=ord_word(a,b); n=len(w); bl,rd=word_colouring(w,m)
    print(a,b,'n=%d -> R>=%d (table >=%d, conj %d)'%(n,n+1,old,math.ceil((a-.5)*(b-1))), longest_ap(n,bl)<=b-1 and not has_red_mc(n,rd,a))
print('reflective table-8 claims, paper (AP_p, MC_q) -> my a=q,b=p')
for p,q,old in [(3,15,28),(3,16,28),(4,11,29),(5,9,33),(6,8,36),(8,6,36),(9,4,27),(9,5,33)]:
    a,b=q,p; w,m=ref_word(a,b); n=len(w); bl,rd=word_colouring(w,m)
    print((p,q),'n=%d -> R_ref>=%d (table >=%d, conj %d)'%(n,n+1,old,math.floor((p-1)*(q-.5))), longest_ap(n,bl)<=b-1 and longest_rap(n,bl)<=b-1 and not has_red_mc(n,rd,a))
# joins
def G3(b):
    return ord_word(3,b)
def join(parts):
    # parts: list of (n_i, blue_i); cross edges red
    off=[];N=0
    for n_,bl_ in parts: off.append(N); N+=n_
    owner=[]
    for idx,(n_,bl_) in enumerate(parts): owner+= [idx]*n_
    def blue(i,j):
        pi,pj=owner[i],owner[j]
        if pi!=pj: return False
        return parts[pi][1](i-off[pi],j-off[pi])
    return N,blue
def conj22(a,b): return math.ceil((3*a*b-5*a)/2)-2*b+5
def g3part(b):
    w,m=G3(b); bl,_=word_colouring(w,m); return (len(w),bl)
def block(k): return (k,lambda i,j:True)
for a,b,parts in [(7,6,[g3part(6)]*3),(8,6,[g3part(6)]*3+[block(5)])]+[(a,4,[g3part(4)]*((a-1)//2)+([block(3)] if a%2==0 else [])) for a in range(3,11)]:
    N,bl=join(parts); rd=lambda i,j: not bl(i,j)
    om=red_clique(N,rd); L=longest_ap(N,bl)
    print('join K%d AP%d: N=%d -> R>=%d conj %d ; redclique=%d maxAP=%d %s'%(a,b,N,N+1,conj22(a,b),om,L,'OK' if om<a and L<b else 'FAIL'))
# K4 AP7 witness
W=json.load(open('/home/user/pnp-recherche/code/gen31/a2/wit_K4_AP7_n22.json'))
C={tuple(map(int,k.split(','))):v for k,v in W.items()}
n=1+max(max(k) for k in C); print('witness n',n,'#edges',len(C), 'values', set(C.values()))
assert len(C)==n*(n-1)//2
red=lambda i,j: C[(min(i,j),max(i,j))]==1; blue=lambda i,j: not red(i,j)
print('K4AP7 witness: red clique',red_clique(n,red),'maxAP',longest_ap(n,blue),'conj22',conj22(4,7))
# also brute-force K4 check
print('bf red K4:',bf_has(n,red,list(itertools.combinations(range(4),2)),4))
