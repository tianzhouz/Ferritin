import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from engine_v23 import build_real_svd_mpo,dmrg_ground_state,_update_left,real_spin_ops
import numpy as np,csv,time
from pathlib import Path
p=Path('wire_trial')
out=Path('refined32')
out.mkdir()
a=np.load(p/'input12.npz')
with (out/'results.csv').open('x',newline='') as f:
 w=csv.writer(f); w.writerow('name seed chi oldE E M flip best_sweep time checkE checkSz'.split())
 for chi in (32,):
  for row in csv.DictReader((p/'results.csv').open()):
    name=row['method'];seed=int(row['seed'])
    order=tuple(np.load(p/(name+'.npz'))['order'])
    key=name+str(seed)
    prev=np.load(Path('corrected22')/(key+'.npz') if chi==18 else Path('refined23')/(key+'_24.npz'))
    row['E']=float(prev['E'])
    t=time.perf_counter()
    W,_=build_real_svd_mpo(a['J'],d=6,h_z=np.full(12,.671714),D_z=a['D'],order=order)
    r=dmrg_ground_state(W,order,warm_mps=[prev[f"A{i}"] for i in range(12)],chi_max=chi,sweeps=8,two_site_sweeps=int(chi>18),tol=1e-9,seed=seed)
    sec=time.perf_counter()-t
    path=out/f'{name}{seed}_{chi}.npz'
    np.savez(path,order=order,E=r['energy'],sz=r['sz_local'],sx=r['sx_local'],trace=r['trace'],orientation=r['orientation_trace'],**{f'A{i}':v for i,v in enumerate(r['mps'])})
    z=np.load(path)
    env=np.ones((1,1,1));N=np.ones((1,1));M=np.zeros((1,1))
    for i,B in enumerate(W):
        A=z[f'A{i}'];env=_update_left(env,A,B)
        def push(X,V): return np.einsum('ij,isk,jsl->kl',X,A,V,optimize=True)
        M=push(M,A)+push(N,A*np.arange(2.5,-3,-1)[None,:,None])
        N=push(N,A)
    de=abs(env.item()/N.item()-r['energy']);dm=abs(M.item()/N.item()-r['total_sz'])
    v=[name,seed,chi,row['E'],r['energy'],r['total_sz'],r['flipped'],r['best_sweep'],sec,de,dm]
    print(*v,flush=True);w.writerow(v);f.flush()
    assert max(de,dm)<1e-8 and r['energy']<=float(row['E'])+1e-8 and r['total_sz']>=-1e-8

