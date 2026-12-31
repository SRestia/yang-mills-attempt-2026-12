import numpy as np
def experiment(f):
    # f axes L,R,U,D. C=partial Gram at L,R
    n,m=f.shape[0],f.shape[2]
    v=f.reshape(n*n,m*m)
    a=v@v.T; b=v.T@v
    X=np.sum(a*a)**2
    Y=np.sum(a.reshape(n,n,n,n).transpose(0,2,1,3).reshape(n*n,n*n).__matmul__(a.reshape(n,n,n,n).transpose(0,2,1,3).reshape(n*n,n*n))**2)
    Z=np.sum(b.reshape(m,m,m,m).transpose(0,2,1,3).reshape(m*m,m*m).__matmul__(b.reshape(m,m,m,m).transpose(0,2,1,3).reshape(m*m,m*m))**2)
    # skew double cover; slab kernel b with four horizontal sites in a ring
    R=np.einsum('abij,bckl,cdmn,daop->ikmojlnp',f,f,f,f,optimize=True).reshape(m**4,m**4)
    W=np.sum(R*R.reshape(m,m,m,m,-1).transpose(2,3,0,1,4).reshape(m**4,m**4))
    return np.array([X-Y-Z+W,Y,Z,W])/X
if __name__=='__main__':
    g=np.random.default_rng(2)
    best=1
    for i in range(5000):
        A=g.normal(size=(2,2,2,2))
        A=A+A.swapaxes(0,1)
        A=A+A.swapaxes(2,3)
        y=experiment(A)
        if y[0]<best:
            f=A;best=y[0];r=y
    print(r,f)
