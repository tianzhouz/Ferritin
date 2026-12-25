import sys,os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
base=Path(__file__).resolve().parent
sys.path.append(str(base.parent))
import atg_engine_v2 as old,engine_v21 as new
import numpy as np,csv
with (base/'results.csv').open('x',newline='') as f:
 w=csv.writer(f)
 w.writerow('n d chi two_site version reported contracted last_loss'.split())
 for n,d,chi,two in [(5,3,2,4),(5,3,9,4),(8,6,8,2),(12,6,16,2)]:
    rng=np.random.default_rng(42)
    mask=np.triu(rng.random((n,n))<.35,1)
    J=rng.uniform(.8,1.5,(n,n))*mask
    J=J+J.T
    W,o=old.build_real_svd_mpo(J,d=d,h_z=np.full(n,.2),D_z=np.full(n,-.05))
    for module in (old,new):
        r=module.dmrg_ground_state(W,o,chi_max=chi,sweeps=6 if n==12 else 4,two_site_sweeps=two,tol=1e-7)
        left=np.ones((1,1,1))
        norm=np.ones((1,1))
        for A,B in zip(r['mps'],W):
            left=old._update_left(left,A,B)
            norm=np.einsum('ij,isk,jsl->kl',norm,A,A,optimize=True)
        E=left.item()/norm.item()
        row=[n,d,chi,two,module.__name__,r['energy'],E,r['max_trunc_err']]
        print(*row,flush=True)
        w.writerow(row);f.flush()
        np.savez(base/f'{n}_{chi}_{module.__name__}.npz',J=J,order=o,trace=r['trace'],sx=r['sx_local'],sz=r['sz_local'],**{f'A{i}':a for i,a in enumerate(r['mps'])})
        if module==old: prev=r
        else:
            assert abs(E-r['energy'])<1e-9
            assert np.allclose(prev['sz_local'],r['sz_local'],atol=1e-7)
