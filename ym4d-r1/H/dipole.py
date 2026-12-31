import numpy as np
from scipy import fft
def nextdiff(q,ax): return np.roll(q,-1,axis=ax)-q
def prevdiff(q,ax): return np.roll(q,1,axis=ax)-q
def make(R):
  a=2*R+1
  z=np.zeros([a]*4)
  z[(R,)*4]=1
  f=fft.dstn(z, type=1, norm='ortho')
  k=4*np.sin(np.pi*np.arange(1,a+1)/(2*(a+1)))**2
  S=sum(k.reshape((1,)*j+(a,)+(1,)*(3-j)) for j in range(4))
  d=fft.idstn(f/S,type=1,norm='ortho')
  return np.pad(d,2)
def calc(b):
  A=[-prevdiff(b,1), prevdiff(b,0), np.zeros_like(b), np.zeros_like(b)]
  F=np.array([nextdiff(A[j],i)-nextdiff(A[i],j) for i in range(4) for j in range(i+1,4)])
  n=b.shape[0]//2
  c=F[0,n,n,n,n]
  h=np.pi/c
  w=np.cos(h*F)
  mass=(1-w).sum()
  T=(A[0][...,n]**2+A[1][...,n]**2).sum()
  Q=(w[[0,1,3],...,n]*F[[0,1,3],...,n]**2).sum()/T
  return c,mass,T,Q
for R in range(0,10):
 print(R,calc(make(R)))
