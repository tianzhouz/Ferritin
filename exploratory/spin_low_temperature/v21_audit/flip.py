import csv,numpy as np
from pathlib import Path
from engine_v21 import build_real_svd_mpo,_update_left
p=Path('wire_trial')
j=np.load(p/'input12.npz')
with (p/'flipped.csv').open('x',newline='') as f:
 w=csv.writer(f);w.writerow(['method','seed','E','M','flipped'])
 for row in csv.DictReader((p/'results.csv').open()):
    name=row['method']; tag=name+row['seed']
    o=tuple(np.load(p/(name+'.npz'))['order'])
    W,_=build_real_svd_mpo(j['J'],d=6,h_z=np.full(12,.671714),D_z=j['D'],order=o)
    a=np.load(p/(tag+'.npz'))
    M=float(row['M']);L=np.ones((1,1,1))
    for i,B in enumerate(W):
        A=a[f'A{i}']
        L=_update_left(L,A[:,::-1,:] if M<0 else A,B)
    assert abs(L.item()-float(row['E'])-2*.671714*min(M,0))<1e-8
    w.writerow([name,row['seed'],L.item(),abs(M),M<0]);print(tag,L.item())
