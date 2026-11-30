import sys,pickle,time
sys.path.insert(0,'.')
from snlib import *; from greedy import *
def beam(n,depth,K):
    states=[([],all_inputs(n))]
    for d in range(depth):
        new=[]
        for L,S in states:
            st=extend_layer(n,L,S,K=K)
            for comps,S1 in st:
                new.append((L+[list(comps)],S1))
        new.sort(key=lambda t:len(t[1]))
        seen=set(); states=[]
        for L,S in new:
            k=sig(S,n)
            if k in seen: continue
            seen.add(k); states.append((L,S))
            if len(states)>=K: break
        print('depth',d+1,[len(s) for l,s in states[:10]],flush=True)
    return states
if __name__=="__main__":
    n=int(sys.argv[1]);D=int(sys.argv[2]);K=int(sys.argv[3])
    st=beam(n,D,K)
    pickle.dump(st,open(f'../beam_n{n}_d{D}.pkl','wb'))
    for L,S in st[:3]: print(len(S),L)
