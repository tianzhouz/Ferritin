import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from u1 import solve
from engine_v23 import atg_layout
import numpy as np
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import time
p=Path('parabola')
def run(t):
 n,m,c,seed=t
 z=np.load(p/f'in{n}.npz')
 start=time.time()
 e,A,q,T=solve(z['J'],z['D'],tuple(z['order']),m,c,sweeps=7,seed=seed)
 np.savez(p/f'r_{n}_{m}_{c}_{seed}.npz',n=n,m=m,c=c,seed=seed,e=e,T=T,seconds=time.time()-start,**{f'A{i}':x for i,x in enumerate(A)},**{f'q{i}':x for i,x in enumerate(q)})
 print(t,e,T[-1,1]-T[-2,1],flush=True)
if __name__=='__main__':
 p.mkdir()
 for n in [12,20,32]:
    z=np.load(f'wire_trial/input{n}.npz')
    o=atg_layout(z['J'],z['J'],mode='hybrid')[0]
    np.savez(p/f'in{n}.npz',J=z['J'],D=z['D'],order=o)
 tasks=[(n,m,c,7) for c in [10,16] for n,h in [(12,14),(20,13),(32,27)] for m in (h,h-1,h+1,h-2)]
 with ProcessPoolExecutor(5) as pool:list(pool.map(run,tasks))
