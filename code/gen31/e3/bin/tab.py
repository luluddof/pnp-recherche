import re,sys
sys.path.insert(0,'bin')
from hs import circ
L=open('dl/1810.05163.txt').read().splitlines()
# parse second table rows r=1..30 for s=18..30, and first table r=1..17
star=[]
for line in L:
    m=re.match(r'^\s*(\d+)\s+((?:\d+∗?\s*)+)$',line)
    if not m: continue
    star.append(line)
for l in star: print(l)
