# fixed word (class labels per vertex), free symmetric class pattern (red/blue between distinct classes), same class -> blue
import sys, itertools
from ram import Enc, add_blue_AP, add_red_K, add_red_MC
from pysat.solvers import Solver
from check import valid
def solve_word(rk,a,b,word,fixed=None,solver='cadical195'):
    labs=sorted(set(word)); n=len(word)
    e=Enc(n); add_blue_AP(e,b)
    if rk=='K': add_red_K(e,a)
    else: add_red_MC(e,a)
    pi={}
    for p,q in itertools.combinations(labs,2):
        v=e.new(); pi[(p,q)]=pi[(q,p)]=v
        if fixed and (p,q) in fixed: e.cls.append([v] if fixed[(p,q)] else [-v])
        if fixed and (q,p) in fixed: e.cls.append([v] if fixed[(q,p)] else [-v])
    for i,j in itertools.combinations(range(n),2):
        x=e.X(i,j); p,q=word[i],word[j]
        if p==q: e.cls.append([-x])
        else: e.cls+= [[-x,pi[(p,q)]],[x,-pi[(p,q)]]]
    with Solver(name=solver,bootstrap_with=e.cls) as s:
        r=s.solve()
        if not r: return False,None,None
        M=set(l for l in s.get_model() if l>0); col={k:(1 if v in M else 0) for k,v in e.x.items()}
        blue=sorted(p+q for p,q in itertools.combinations(labs,2) if pi[(p,q)] not in M)
        return True,col,blue
if __name__=='__main__':
    rk=sys.argv[1]; a=int(sys.argv[2]); b=int(sys.argv[3]); word=sys.argv[4]
    r,col,blue=solve_word(rk,a,b,word)
    print(rk,a,b,word,len(word),r, (valid(col,len(word),(rk,a),b), 'blue class pairs:',blue) if r else '')
