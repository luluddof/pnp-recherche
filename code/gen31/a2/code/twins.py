# group vertices into classes: same class iff blue to each other and same colour to all others
import json, sys
d=json.load(open(sys.argv[1])); col={tuple(map(int,k.split(','))):v for k,v in d.items()}
n=max(j for i,j in col)+1
C=lambda i,j: col[(min(i,j),max(i,j))]
cls=[]; lab=[None]*n
for v in range(n):
    for k,c in enumerate(cls):
        u=c[0]
        if C(u,v)==0 and all(C(u,x)==C(v,x) for x in range(n) if x not in (u,v)):
            c.append(v); lab[v]=k; break
    else: cls.append([v]); lab[v]=len(cls)-1
L='ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz'
print('word',''.join(L[x] for x in lab), 'classes',len(cls))
m=len(cls)
print('blue class pairs:',' '.join(L[p]+L[q] for p in range(m) for q in range(p+1,m) if C(cls[p][0],cls[q][0])==0))
