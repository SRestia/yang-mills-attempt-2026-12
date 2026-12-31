"""Integer walk and characteristic count cross-check for the finite volume arguments."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import comb

def next_point(v,s):
    w=list(v)
    w[s//2]=(w[s//2]+(1 if s%2 else -1))%4
    return tuple(w)

def count(n):
    # Root at origin. Fix first step and multiply by 6 (signed coordinate symmetry).
    start=(0,0,0)
    states=Counter({(next_point(start,0),0):1})
    for j in range(n-1):
        nxt=Counter()
        for (p,d),c in states.items():
            for e in range(6):
                if e==d^1: continue
                nxt[(next_point(p,e),e)]+=c
        states=nxt
    return 64*6*sum(v for (p,d),v in states.items() if p==start and d!=1)

assert [count(j) for j in [4,6,8,10]] == [1920,30720,762240,19415040]
s=Q(13,100)
det=(1-s*s)**128
for j in range(7):
    det*=(1-(2*j-6)*s+5*s*s)**comb(6,j)
assert det>Q(84,100)
print('det',float(det))
for p,q,d in [(Q(108,1000),Q(134,1000),2),(Q(1,5),Q(52,1000),1)]:
    theta=max(q/(d*p*(1-p)**4),q**3/(d*p**3))
    assert theta<=1 and p*theta<=s
    print('d, theta, p*theta',d,float(theta),float(p*theta))
print('verified')
