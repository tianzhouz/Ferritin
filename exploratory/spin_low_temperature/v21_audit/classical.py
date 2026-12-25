import numpy as np
def start(J,D,order,target,rng):
    n=len(J);N=80
    x=np.array([np.bincount(rng.choice(n*5,target,replace=False)//5,minlength=n) for _ in range(N)])
    K=J+2*np.diag(D)
    def energy(x):
        z=2.5-x
        return .5*((z@K)*z).sum(1)
    E=energy(x)
    a=np.arange(N)
    for t in np.geomspace(120,.05,2000):
        i,j=rng.integers(0,n,(2,N))
        y=x.copy()
        delta=np.minimum(np.minimum(x[a,i],5-x[a,j]),rng.integers(1,6,N))
        y[a,i]-=delta;y[a,j]+=delta
        f=energy(y)
        ok=f-E < -t*np.log(rng.random(N))
        x[ok]=y[ok];E[ok]=f[ok]
    return x[E.argmin(),list(order)]
