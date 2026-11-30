import sys,pickle,time
sys.path.insert(0,'.')
from snlib import *; from greedy import *
nB=int(sys.argv[1]); nb=int(sys.argv[2]); K=int(sys.argv[3])
L16=vv16(); S16=outputs(16,L16)
bst=pickle.load(open(f'../beam_n{nB}_d5.pkl','rb'))
allst=[]
for b in range(nb):
    LB,SB=bst[b]
    n,L,S=stack_sym(16,L16,S16,nB,LB,SB)
    print('stack',b,len(SB),len(S),is_sym_net(n,L),flush=True)
    st=extend_layer(n,L,S,K=K)
    for c,s in st[:8]: allst.append((len(s),b,c,s,L))
allst.sort(key=lambda t:t[0])
print([ (t[0],t[1]) for t in allst[:16]])
pickle.dump([(t[4],t[2],t[3]) for t in allst],open(f'../p{16+nB}_6.pkl','wb'))
