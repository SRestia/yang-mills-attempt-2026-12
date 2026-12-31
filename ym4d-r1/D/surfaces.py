"""Find a cubical crosscap by a mod 2 search, verify by link cycles."""
from itertools import combinations,product
from collections import defaultdict,Counter
from functools import lru_cache
from random import Random

def step(p,i): return p[:i]+(p[i]+1,)+p[i+1:]
@lru_cache(None)
def faces(c):
    p,dirs=c
    return frozenset((v,dirs[:j]+dirs[j+1:]) for j,i in enumerate(dirs) for v in (p,step(p,i)))

def check(s,verbose=False):
    deg=Counter(e for f in s for e in faces(f))
    if not s or set(deg.values())!={2}: return
    links=defaultdict(lambda: defaultdict(set))
    for f in s:
        for e1,e2 in combinations(faces(f),2):
            for v in faces(e1)&faces(e2):
                links[v][e1].add(e2)
                links[v][e2].add(e1)
    chi=len(links)-len(deg)+len(s)
    if chi%2!=1: return
    for v, g in links.items():
        queue=[next(iter(g))]
        seen=set(queue)
        for e in queue:
            assert len(g[e])==2
            for n in g[e]-seen: seen.add(n); queue.append(n)
        if len(seen)!=len(g): return
    if verbose: print('V,E,F,X',len(links),len(deg),len(s),chi)
    return chi

def search(dims,rounds=10000):
    cubes=[(p,dirs) for dirs in combinations(range(4),3) for p in product(*(range(x+int(i not in dirs)) for i,x in enumerate(dims)))]
    rand=Random(1)
    s=set()
    used=set()
    for n in range(rounds):
        c=rand.choice(cubes)
        t=s^faces(c)
        deg=Counter(e for f in t for e in faces(f))
        if max(deg.values(),default=0)>2: continue
        s=t; used^={c}
        if check(s,True):
            print('found',dims,n)
            print(sorted(used))
            return True
if __name__=='__main__':
    for dims in [(1,1,1,2),(1,1,2,2),(1,2,2,2),(2,2,2,2)]:
        if search(dims): break
