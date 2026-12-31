"""Numerical spot checks for weakboxes.md and toron.md. No external data."""
import os
for key in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):
    os.environ[key]='1'
from itertools import combinations,product
import numpy as np
from scipy.linalg import null_space

def run(n,theta):
    print('box',n,'phase',theta)
    v=int(np.prod(n))
    vertices=list(product(*(range(t) for t in n)))
    def advance(x,i):
        return x[:i]+((x[i]+1)%n[i],)+x[i+1:]
    D=np.zeros((4,v,v),dtype=complex)
    tree=[]
    wraps=[]
    for a,x in enumerate(vertices):
        for i in range(4):
            b=vertices.index(advance(x,i))
            D[i,a,a]=1
            D[i,a,b]=-np.exp(1j*theta[i]) if x[i]==n[i]-1 else -1
            if all(x[j]==0 for j in range(i+1,4)):
                if x[i]<n[i]-1: tree.append(i*v+a)
                elif sum(x)==n[i]-1: wraps.append(i*v+a)
    assert len(tree)==v-1 and len(wraps)==4
    C=np.zeros((6,v,4,v),dtype=complex)
    for j,(a,b) in enumerate(combinations(range(4),2)):
        C[j,:,a,:]=D[b]
        C[j,:,b,:]=-D[a]
    C=C.reshape(6*v,4*v); D=D.reshape(4*v,v)
    assert np.max(np.abs(C@D))<1e-10
    Dr=D[:,1:]
    S=null_space(Dr.conj().T)
    B=np.eye(4*v)[:,[i for i in range(4*v) if i not in tree]]
    P=S.conj().T@B
    J=np.linalg.slogdet(Dr.conj().T@Dr)[1]/2
    vals=np.array([sum(4*np.sin((2*np.pi*x[i]+theta[i])/(2*n[i]))**2 for i in range(4)) for x in vertices])
    assert abs(np.linalg.slogdet(P)[1]+J)<1e-9
    assert np.max(abs(np.sort(vals)-np.linalg.eigvalsh(D.conj().T@D)))<1e-9
    if theta==[0]*4:
        assert abs(J-.5*(sum(np.log(vals[1:]))-np.log(v)))<1e-8
    w=np.linalg.eigvalsh((C@S).conj().T@(C@S))
    want=np.sort(np.concatenate(([0],np.repeat(vals,3))))
    assert np.max(abs(w-want))<1e-9
    high=C[:,[i for i in range(4*v) if i not in tree+wraps]]
    low=np.linalg.svd(high,compute_uv=False)[-1]
    assert low>1e-6
    print('log J',round(J,8),'min singular fixed roots',round(low,8))
    if theta==[0]*4:
        hol=np.zeros((4*v,4))
        for a,x in enumerate(vertices):
            for i in range(4):
                hol[i*v+a,i]=(x[i]==n[i]-1)
        h=hol-Dr@np.linalg.solve(Dr.conj().T@Dr,Dr.conj().T@hol)
        assert abs(np.linalg.slogdet(h.conj().T@h)[1]/2-np.log(v))<1e-8

if __name__=='__main__':
    for angles in [[0]*4,[.2,-.7,1.4,.9],[np.pi,0.,np.pi,0.]]:
        run((3,3,3,3),angles)
    print('all finite tests passed')
