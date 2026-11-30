# extend a fixed colouring (given word, C5 blow-up) by inserting k free vertices at given gap positions; SAT for the rest
import sys, itertools
from ram import Enc, add_blue_AP, add_red_K, add_red_MC, show
from pysat.solvers import Solver
from constr import col_from_word, word3
from check import valid
def run(rk,a,b,w,gaps,solver='cadical195'):
    # gaps: list of (position in w, count) inserting count new vertices before w[pos]
    lab=[]; 
    gd=dict(gaps)
    for p in range(len(w)+1):
        lab+= ['*']*gd.get(p,0)
        if p<len(w): lab.append(w[p])
    n=len(lab)
    old=[i for i in range(n) if lab[i]!='*']
    wc,_=col_from_word(w)
    e=Enc(n); add_blue_AP(e,b)
    if rk=='K': add_red_K(e,a)
    else: add_red_MC(e,a)
    for (p,q) in itertools.combinations(range(len(old)),2):
        x=e.X(old[p],old[q]); e.cls.append([x] if wc[(p,q)] else [-x])
    with Solver(name=solver,bootstrap_with=e.cls) as s:
        r=s.solve()
        if r:
            M=set(l for l in s.get_model() if l>0); col={k:(1 if v in M else 0) for k,v in e.x.items()}
            return r,''.join(lab),col,n
        return r,''.join(lab),None,n
if __name__=='__main__':
    rk=sys.argv[1]; a=int(sys.argv[2]); b=int(sys.argv[3]); k=int(sys.argv[4])
    w=word3(b)
    L=len(w)
    for p in range(L+1):
        r,lab,col,n=run(rk,a,b,w,[(p,k)])
        print(p,lab,r, valid(col,n,(rk,a),b) if r else '',flush=True)
