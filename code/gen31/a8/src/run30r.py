# n=30 via 32-channel symmetric network sorting all inputs with x_c=0, x_{31-c}=1 (c chosen in outer VV16 half, i.e. A-channel a and 15-a)
import sys,pickle,time
sys.path.insert(0,'.')
from snlib import *; from greedy import *
K=int(sys.argv[1])
L16=vv16(); S16=outputs(16,L16)
X=all_inputs(16)
res=[]
for a in range(8):
    Xa=X[(((X>>U(a))&U(1))==0)&(((X>>U(15-a))&U(1))==1)]
    SA=apply_layers(Xa,L16)
    n,L,S=stack_sym(16,L16,SA,16,L16,S16)
    print('remove A-ch',a,'SA',len(SA),'S',len(S),flush=True)
    res.append((len(S),a,SA))
res.sort()
out=[]
for sz,a,SA in res[:3]:
    n,L,S=stack_sym(16,L16,SA,16,L16,S16)
    st=extend_layer(n,L,S,K=K)
    for c,s in st[:6]: out.append((len(s),a,c,s,L))
out.sort(key=lambda t:t[0])
print([(t[0],t[1]) for t in out[:12]])
pickle.dump([(t[4],t[2],t[3],t[1]) for t in out],open('../p30r_6.pkl','wb'))
