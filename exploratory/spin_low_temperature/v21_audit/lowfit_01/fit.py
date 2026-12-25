import numpy as np,csv
z=np.load('four_levels.npz')
E,M,J,D=[z[k] for k in ['E','M','J','D']]
# Check isotropic parent multiplets and follow ordered sector levels.
a=np.indices((6,)*4).reshape(4,-1).T
parent=[]
for m in range(11):
 x=a[10-a.sum(1)==m]; s=2.5-x
 h=np.diag(((s@J)*s).sum(1)/2)
 ids={tuple(t):i for i,t in enumerate(x)}
 for i,t in enumerate(x):
    for j in range(4):
     for k in range(4):
      if j!=k and t[j]<5 and t[k]>0:
       u=t.copy();u[j]+=1;u[k]-=1
       h[i,ids[tuple(u)]]=J[j,k]*np.sqrt((5-t[j])*(t[j]+1)*t[k]*(6-t[k]))/2
 parent.append(np.linalg.eigvalsh(h))
 assert np.allclose(np.linalg.eigvalsh(h+np.diag(s**2@D)),E[M==m],atol=1e-8,rtol=0)
spins=[max(j for j in range(11) if min(abs(parent[j]-e))<1e-7) for e in parent[0][:5]]
print('parents',spins)
models={};bands=[]
with open('fits.csv','w',newline='') as f:
 w=csv.writer(f);w.writerow(['band','spin','degree','C','D','B4','test_m','max_test_error_K'])
 for i,S in enumerate(spins[:3]):
    m=np.arange(-S,S+1); y=np.array([E[M==j][i] for j in m])
    for degree in [1,2]:
        fit=[0,S] if degree==1 else [0,S//2,S]
        c=np.polynomial.polynomial.polyfit(np.square(fit),y[S+np.array(fit)],degree)
        pred=np.polynomial.polynomial.polyval(m*m,c)
        test=np.setdiff1d(np.arange(S+1),fit)
        err=max(abs(pred[test+S]-y[test+S])) if len(test) else None
        row=[i,S,degree*2,*c,*([0] if degree==1 else []),str(test),err];print(row);w.writerow(row)
        if i==0:models[str(degree*2)]=(pred,m)
    bands.append((pred,m))
    if i:models[f'{i+1}bands']=tuple(np.concatenate(t) for t in zip(*bands))
def obs(e,m,b,t):
 u=e-1.343428*b*m;p=np.exp(-(u-min(u))/t);p/=p.sum()
 return np.array([2*(p@m),2*1.343428*(p@((m-p@m)**2))/t])
with open('curves.csv','w',newline='') as f:
 w=csv.writer(f);w.writerow(['B_T','T_K','model','moment_muB','slope_muB_per_T','exact_mu','exact_slope','abs_mu_error','abs_slope_error'])
 for b in [0,.5,5,10,20,30,40,55]:
    for t in [.1,.5,1,1.52,2,3,5]:
        ref=obs(E,M,b,t)
        for key,(e,m) in models.items():
            val=obs(e,m,b,t)
            w.writerow([b,t,key,*val,*ref,*abs(val-ref)])
            if (b,t) in [(.5,2),(5,3),(55,1.52),(0,2)]:print(b,t,key,*np.round([*val,*ref],8))
