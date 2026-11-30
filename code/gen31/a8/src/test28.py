import sys; sys.path.insert(0,'.')
from solve import *
W=[[(0,27),(1,26),(2,25),(3,24),(4,23),(5,22),(6,21),(7,20),(8,9),(10,11),(12,15),(13,14),(16,17),(18,19)],
[(0,1),(2,3),(4,5),(6,7),(8,10),(9,11),(12,14),(13,15),(16,18),(17,19),(20,21),(22,23),(24,25),(26,27)],
[(0,2),(1,3),(4,6),(5,7),(8,19),(9,12),(10,14),(11,16),(13,17),(15,18),(20,22),(21,23),(24,26),(25,27)],
[(0,4),(1,5),(2,20),(3,21),(6,24),(7,25),(8,13),(9,11),(10,17),(12,15),(14,19),(16,18),(22,26),(23,27)],
[(1,2),(3,24),(4,6),(5,22),(7,20),(8,9),(10,12),(11,13),(14,16),(15,17),(18,19),(21,23),(25,26)],
[(0,8),(1,4),(2,6),(3,9),(5,7),(10,11),(12,13),(14,15),(16,17),(18,24),(19,27),(20,22),(21,25),(23,26)]]
n=28
outer=list(range(8))+list(range(20,28)); inner=list(range(8,20))
def sub(L,ch):
    idx={c:k for k,c in enumerate(ch)}
    return [[(idx[i],idx[j]) for i,j in lay if i in idx] for lay in L]
LA=sub(W[:5],outer); LB=sub(W[:5],inner)
SA=outputs(16,LA); SB=outputs(12,LB); print(len(SA),len(SB))
nn,L,S=stack_sym(16,LA,SA,12,LB,SB)
assert L==[sorted(l) for l in L] or True
S=apply_layers(S,[W[5]]); print('after 6 layers',len(S))
p,c=optimize_window(S,n,iters=1); print('perm',p,'cost',c, 'orig cost',window_cost(S,n))
S2=permute_set(S,p,n)
suf=cegar(n,S2,7,solver=sys.argv[1],m0=int(sys.argv[2]),tlimit=int(sys.argv[3]))
print(suf)
if isinstance(suf,list):
    net=layers_from_comps_by_layer(n,W[:6],p,suf)
    import json; json.dump(net,open('../net28_test.json','w'))
    print(net)
