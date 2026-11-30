import json, itertools
from collections import Counter
def inv(C):
    r=len(C); s=len(C[0])
    mult=Counter(c for row in C for c in row)
    N=sorted(sum(1 for j,l in itertools.combinations(range(s),2) if C[i][j]==C[k][l]) for i,k in itertools.combinations(range(r),2))
    M=sorted(sum(1 for i,k in itertools.combinations(range(r),2) if C[i][j]==C[k][l]) for j,l in itertools.combinations(range(s),2))
    return (tuple(sorted(mult.values())),tuple(N),tuple(Counter(M).items()))
def load():
    out=[]
    for z in ['R4','R3a','R3b']:
        for A,B in json.load(open('graded_%s.json'%z)):
            out.append((z,A,B))
    return out
if __name__=="__main__":
    cl={}
    for z,A,B in load():
        C=[[a^b for b in B] for a in A]
        cl.setdefault(inv(C),[]).append((z,A,B))
    for k,v in cl.items(): print(len(v),Counter(x[0] for x in v),k[0],Counter(k[1]),k[2])
    json.dump([v[0] for v in cl.values()],open('reps.json','w'))
