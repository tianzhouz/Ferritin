from packed import packed
"""U(1) two-site DMRG. Charges count spin lowerings. Energies in kelvin."""
import numpy as np
from engine_v23 import build_real_svd_mpo,_update_left,_update_right,_lanczos_ground

def solve(J,D,order,M,chi=24,sweeps=6,d=6,seed=7,fast=True):
    n=len(J)
    target=n*(d-1)/2-M
    if int(target)!=target or not 0<=target<=n*(d-1): raise ValueError('invalid sector')
    W,o=build_real_svd_mpo(J,d=d,D_z=D,order=order)
    rng=np.random.default_rng(seed)
    digits=np.bincount(rng.choice(n*(d-1),int(target),replace=False)//(d-1),minlength=n)
    A=[np.eye(d)[x].reshape(1,d,1) for x in digits]
    q=[np.array([x]) for x in np.cumsum([0]+list(digits))]
    env=[np.ones((1,1,1)) for _ in range(n+1)]
    for i in range(n-1,0,-1):env[i]=_update_right(env[i+1],A[i],W[i])
    trace=[]; best=np.inf
    for sw in range(sweeps):
        worst=0.; small=full=0
        for right in (True,False):
            for i in (range(n-1) if right else range(n-2,-1,-1)):
                l,r=len(q[i]),len(q[i+2])
                row=(q[i][:,None]+np.arange(d)).ravel()
                col=(q[i+2][None,:]-np.arange(d)[:,None]).ravel()
                idx=np.flatnonzero(row[:,None]==col)
                X=np.zeros(l*d*d*r)
                full+=X.size;small+=len(idx)
                def mv(v):
                    X[idx]=v
                    t=np.tensordot(env[i],X.reshape(l,d,d,r),axes=(2,0))
                    t=np.tensordot(t,W[i],axes=([1,2],[0,3]))
                    t=np.tensordot(t,W[i+1],axes=([3,1],[0,3]))
                    return np.tensordot(t,env[i+2],axes=([1,3],[2,1])).ravel()[idx]
                if fast: mv=packed(env[i],W[i],W[i+1],env[i+2],idx)
                init=(A[i].reshape(l*d,-1)@A[i+1].reshape(-1,d*r)).ravel()[idx]
                if sw<2:init+=1e-5*rng.normal(size=init.size)
                _,v=_lanczos_ground(mv,init,max_iter=min(32,len(idx)),tol=1e-10)
                X[idx]=v
                parts=[]
                for charge in np.intersect1d(row,col):
                    a,b=np.flatnonzero(row==charge),np.flatnonzero(col==charge)
                    U,s,V=np.linalg.svd(X.reshape(l*d,d*r)[np.ix_(a,b)],full_matrices=False)
                    parts.extend((val,charge,a,b,U[:,j],V[j]) for j,val in enumerate(s))
                parts.sort(key=lambda p:-p[0])
                k=min(chi,sum(p[0]>1e-14 for p in parts))
                worst=max(worst,sum(p[0]**2 for p in parts[k:]))
                norm=np.linalg.norm([p[0] for p in parts[:k]])
                B=np.zeros((l*d,k));C=np.zeros((k,d*r))
                q[i+1]=np.array([p[1] for p in parts[:k]])
                for j,(val,_,a,b,u,v) in enumerate(parts[:k]):
                    B[a,j]=u*(1 if right else val/norm)
                    C[j,b]=v*(val/norm if right else 1)
                A[i]=B.reshape(l,d,k);A[i+1]=C.reshape(k,d,r)
                env[i+1]=_update_left(env[i],A[i],W[i]) if right else _update_right(env[i+2],A[i+1],W[i+1])
        E=_update_right(env[1],A[0],W[0]).item()
        trace.append((sw+1,E,worst,small,full))
        if E<best:best=E;state=[x.copy() for x in A];charges=[x.copy() for x in q]
    return best,state,charges,np.array(trace)

