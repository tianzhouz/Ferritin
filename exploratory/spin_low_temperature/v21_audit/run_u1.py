from u1 import *
from pathlib import Path
import sys,csv,time
out=Path(sys.argv[1]);out.mkdir()
J,D=[np.load('wire_trial/input12.npz')[k] for k in ('J','D')]
o=tuple(np.load('wire_trial/hybrid.npz')['order'])
with (out/'levels.csv').open('x',newline='') as f:
 w=csv.writer(f);w.writerow(['chi','M','Ezero','Ehalf','last_change','packed','dense','seconds'])
 for chi in map(int,sys.argv[2:]):
    for m in (14,13,15):
        t=time.perf_counter()
        e,A,q,T=solve(J,D,o,m,chi,sweeps=7)
        row=[chi,m,e,e-.671714*m,T[-1,1]-T[-2,1],*T[-1,3:],time.perf_counter()-t]
        print(*row,flush=True);w.writerow(row);f.flush()
        np.savez(out/f'm{m}_{chi}.npz',J=J,D=D,order=o,trace=T,**{f'A{i}':x for i,x in enumerate(A)},**{f'q{i}':x for i,x in enumerate(q)})
