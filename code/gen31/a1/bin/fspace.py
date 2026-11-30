# identify the 5-dim "z" subspace F of W common to images of all pencil members; test Pfaffian structure (5 linear syzygies)
import sys
exec(open('vertex.py').read().split("# find a rational root")[0])
w=len(S[0])
def St(t): return [[ (S[0][i][j]+t*S[1][i][j])%p for j in range(w)] for i in range(w)]
# image of S_t = row space; intersection of three images via kernels of annihilators
def ann(A):  # annihilator of row space: vectors y with A y = 0 -> rowspace = ann(ker)
    Kk,kd=nmod_mat(A,p).nullspace(); return [[int(Kk[i,j]) for i in range(w)] for j in range(kd)]
# x in Im(S_t) for all t  <=> x orthogonal to ker(S_t) for all t
kers=[]
for t in (0,1,7,123):
    kers+=ann(St(t))
Fb,fd=nmod_mat(kers,p).nullspace(); print('dim of common image F:',fd)
F=[[int(Fb[i,j]) for i in range(w)] for j in range(fd)]
fq=[[sum(c*Q[i][a] for i,c in enumerate(f))%p for a in range(N)] for f in F]  # quadrics in monomial basis
# linear syzygies: sum_j l_j f_j = 0, l_j linear: unknowns 7*fd; map to cubic monomials
M3=[]
for c in itertools.combinations_with_replacement(range(n+1),3):
    e=[0]*(n+1)
    for i in c: e[i]+=1
    M3.append(tuple(e))
ix3={m:i for i,m in enumerate(M3)}
cols=[]
for j,fqq in enumerate(fq):
    for v in range(n+1):
        col=[0]*len(M3)
        for a,ma in enumerate(M):
            if fqq[a]:
                mm=list(ma); mm[v]+=1; col[ix3[tuple(mm)]]=(col[ix3[tuple(mm)]]+fqq[a])%p
        cols.append(col)
A=nmod_mat([list(r) for r in zip(*cols)],p)
print('linear syzygies among the',fd,'quadrics of F:',len(cols)-A.rank())
# Hilbert function of ideal (F) in degree 3 and 4
print('dim (F)_3 =',A.rank(),' (V_5 Pfaffian ideal: 30)')
