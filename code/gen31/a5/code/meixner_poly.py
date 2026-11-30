import sys
sys.path.insert(0, sys.path[0])
exec(open(sys.path[0]+'/meixner.py').read().split('cases = [')[0])
from fractions import Fraction as Fr
ok=True
for A,fam in ((2,'I'),(2,'II'),(3,'II')):
    for b in (Fr(1,2),Fr(1),Fr(2),Fr(3),Fr(5,3),Fr(7)):
        g = 0 if fam=='I' else b
        m=egf_moments(A,b,g,1); K=sfrac(alphas(A,b,fam,1))
        ok = ok and (m==K)
print('A079641/A195204/A195205 polynomial families (beta in 1/2,1,2,3,5/3,7):', ok)
