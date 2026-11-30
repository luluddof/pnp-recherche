from apdp import longest_ap
def L(word):
    w=['ABCDE'.index(ch) for ch in word]; n=len(w)
    return longest_ap(n,lambda i,j:(w[i]-w[j])%5 in (0,1,4))
def F1(t): return 'C'+'D'*(t-1)+'C'*t+'E'*(t+1)+'A'*(t-1)+'B'*(t-1)
def F2(t): return 'C'+'D'*(t-1)+'C'*t+'E'*(t+1)+'B'*(t-1)+'A'*(t-1)
if __name__=="__main__":
  for t in range(2,9):
    for f in (F1,F2):
        w=f(t); print(t,f.__name__,w,len(w),'longestAP',L(w),'need <=',2*t)
