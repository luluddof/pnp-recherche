import json,sys
L=json.load(open(sys.argv[1])); n=int(sys.argv[2])
comps=[c for lay in L for c in lay]
# layer disjointness check
for k,lay in enumerate(L):
    ch=[x for c in lay for x in c]; assert len(ch)==len(set(ch)),k
print(n,len(comps)); [print(a,b) for a,b in comps]
