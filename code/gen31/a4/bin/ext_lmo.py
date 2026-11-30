import sys; sys.path.insert(0,'.')
from core import *; from ext import *
n=5; N=32; full=31; e=[1<<i for i in range(n)]; H=e+[full^x for x in e]
rem=set(H)|{h^e[0]^e[1] for h in H}
B=[x for x in range(N) if x not in rem]
C=graded(H,B); print(len(B), len(set(v for r_ in C for v in r_)))
for nm in (0,1):
    ex=extend_signed(C,nm); print('newmax',nm,'extensions',len(ex),'signable',sum(1 for _,ok in ex if ok))
for nm in (2,3,4,10):
    ex=extend_signed(C,nm); print('newmax',nm,'extensions',len(ex),'signable',sum(1 for _,ok in ex if ok))
# sanity: remove a column from the [10,16,28] and re-extend: original column must be found
C15=[row[:15] for row in C]; ex=extend_signed(C15,0); print('15->16 extensions',len(ex),'signable',sum(ok for _,ok in ex), 'orig found',[row[15] for row in C] in [x for x,_ in ex])
