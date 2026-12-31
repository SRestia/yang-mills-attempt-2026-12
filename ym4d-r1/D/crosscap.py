from itertools import combinations
from collections import defaultdict,Counter
triangles = ('123','134','145','156','126','246','235','245','346','356')
dir_index = {1:1,2:-1,3:2,6:-2,4:3,5:4}
def vec(*which):
    x=[0]*4
    for i in which:
        j=dir_index[i]
        x[abs(j)-1]+=1 if j>0 else -1
    return tuple(x)
F=[]
for t in triangles:
    face=set(map(int,t))
    for i in sorted(face):
        j,k=sorted(face-{i})
        if vec(j,k)==vec():continue
        F.append((vec(i),vec(i,j),vec(i,j,k),vec(i,k)))
def down(x): return (*x[:-1], x[-1]-1)
cap = [f for f in F if all(x[2:]==(0,0) for x in f)]
assert len(cap)==4
F = [f for f in F if f not in cap]+[tuple(map(down,f)) for f in cap]
for f in cap:
    for v,w in zip(f,f[1:]+f[:1]):
        if v!=vec() and w!=vec():
            F.append((v,w,down(w),down(v)))
deg=Counter()
links=defaultdict(lambda: defaultdict(set))
for f in F:
    for i,v in enumerate(f):
        u,w=f[i-1],f[(i+1)%4]
        assert sum(abs(x-y) for x,y in zip(v,w))==1
        deg[tuple(sorted([v,w]))]+=1
        links[v][u].add(w)
        links[v][w].add(u)
print(len(F),len(deg),set(deg.values()),len(links))
V=0
for v,g in links.items():
    todo=set(g)
    while todo:
        V+=1
        q=[todo.pop()]
        for x in q:
            assert len(g[x])==2
            for y in g[x]&todo:
                q.append(y)
                todo.remove(y)
        print(v,len(q))
print('chi=',V-len(deg)+len(F))


# Integrate SU(2) corner colors with epsilon_{01}=1.
assert len(F)==34 and len(deg)==68 and set(deg.values())=={2} and V==len(links)==35
along=defaultdict(list)
for i,f in enumerate(F):
    for v,w in zip(f,f[1:]+f[:1]):
        along[tuple(sorted((v,w)))].append((i,v<w))
constraints=defaultdict(list)
for edge,((i,r),(j,s)) in along.items():
    for x in edge:
        constraints[i,x].append(((j,x),int(r==s)))
        constraints[j,x].append(((i,x),int(r==s)))
colors={}
for x in links:
    roots=[v for v in constraints if v[1]==x]
    q=[roots[0]]
    colors[q[0]]=0
    for v in q:
        for w,b in constraints[v]:
            if w in colors: assert colors[v]^colors[w]==b
            else:
                colors[w]=colors[v]^b
                q.append(w)
    assert len(q)==len(roots)
    # A simultaneous flip of all colors at x preserves this sign.
    assert sum(b for v in roots for w,b in constraints[v])%4==0
negative=sum(colors[i,x] for edge,((i,r),(j,s)) in along.items() if r==s for x in edge)
assert negative%2
print("Haar integral =",(-1)**negative,"* 2^",V-len(deg))
