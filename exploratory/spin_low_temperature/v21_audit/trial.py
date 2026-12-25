import sys,os
os.environ['OPENBLAS_NUM_THREADS']='1'
sys.path.append('..')
from run_ferritin_validation import build_ferrihydrite_cluster
from engine_v21 import *
import csv,time,math
from pathlib import Path
out=Path('wire_trial')
out.mkdir()
for n in (12,20,32):
 J,D,xyz,sub,surf=build_ferrihydrite_cluster(n,42+n)
 np.savez(out/f'input{n}.npz',J=J,D=D,xyz=xyz,sub=sub,surf=surf)
 print(n,'equal pairs',sum(np.array_equal(np.delete(J[i],[i,j]),np.delete(J[j],[i,j])) for i in range(n) for j in range(i)))
n=12
J,D,*_=build_ferrihydrite_cluster(n,54)
start=time.perf_counter()
F=(1<<n)-1
dp=[(1,0.,())]
dims=[1]
for mask in range(1,F+1):
 l=[i for i in range(n) if mask>>i&1]
 r=[i for i in range(n) if not mask>>i&1]
 C=J[np.ix_(l,r)]
 dim=2+3*int(np.linalg.matrix_rank(C)) if r else 1
 dims.append(dim)
 v,w,o=min(dp[mask^(1<<i)] for i in l)
 i=next(i for i in l if i not in o)
 dp.append((v*dim,w+abs(C).sum(),o+(i,)))
plan=time.perf_counter()-start
print('plan',plan)
with (out/'results.csv').open('x',newline='') as f:
 w=csv.writer(f);w.writerow('method seed cost peak bytes seconds E M order identity_size bound'.split())
 for name,o in [('hybrid',atg_layout(J,J,mode='hybrid')[0]),('wireDP',dp[-1][2])]:
    o=tuple(map(int,o))
    cost=sum(math.log2(dims[sum(1<<i for i in o[:k])]) for k in range(1,n))
    C=J[np.ix_(o[:6],o[6:])]
    import itertools
    for k in range(6,0,-1):
        pairs=list(itertools.combinations(range(6),k))
        sub=next((x for a in pairs for b in pairs if ((x:=C[np.ix_(a,b)])!=0).sum()==k and (x.sum(0)>0).all() and (x.sum(1)>0).all()),None)
        if sub is not None:break
    Y=np.kron((sub/sub.sum(1)[:,None])[:,np.argmax(sub,axis=1)],np.eye(3))
    assert np.array_equal(Y,np.eye(3*k))
    np.savez(out/(name+'.npz'),C=C,sub=sub,Y=Y,order=o,dp_seconds=plan)
    eps=.1;q=16;b=2
    bound=math.ceil((1-eps**2)*3*k*(q-math.log2(1+eps/math.sqrt(1-eps**2)))/(q+b))
    for seed in (7,17,27):
        t=time.perf_counter()
        W,_=build_real_svd_mpo(J,d=6,h_z=np.full(n,.671714),D_z=D,order=o)
        a=dmrg_ground_state(W,o,chi_max=18,sweeps=6,two_site_sweeps=2,tol=1e-6,seed=seed)
        row=[name,seed,cost,a['max_mpo_dim'],a['mpo_bytes'],time.perf_counter()-t,a['energy'],a['total_sz'],o,3*k,bound]
        w.writerow(row);f.flush();print(*row,flush=True)
        np.savez(out/f'{name}{seed}.npz',trace=a['trace'],sz=a['sz_local'],**{f'A{i}':v for i,v in enumerate(a['mps'])})
