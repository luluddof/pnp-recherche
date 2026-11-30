# words u in {C,D}^(2t) with |D|=t-1, then E^(t+1), then v in {A,B}^(2t-2) with |A|=t-1
import itertools, sys
from fam import L
t=int(sys.argv[1])
def words(n,k,ch0,ch1):
    for S in itertools.combinations(range(n),k):
        yield ''.join(ch1 if i in S else ch0 for i in range(n))
U=list(words(2*t,t-1,'C','D')); V=list(words(2*t-2,t-1,'B','A'))
good=[]
for u in U:
    for v in V:
        w=u+'E'*(t+1)+v
        if L(w)<=2*t: good.append((u,v))
print('t',t,'good',len(good),'of',len(U)*len(V))
from collections import Counter
print('u values:',sorted(Counter(u for u,v in good).items()))
print('v values:',sorted(Counter(v for u,v in good).items()))
