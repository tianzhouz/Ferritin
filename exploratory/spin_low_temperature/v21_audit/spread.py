import numpy as np,csv
from pathlib import Path
with open('spin_spread.csv','x',newline='') as f:
 w=csv.writer(f);w.writerow(['stage','case','energy','mean_Sz','variance_Sz'])
 for folder,suffix in [('corrected22',''),('refined23','_18'),('refined23','_24'),('refined32','_32')]:
    vals=[]
    for path in Path(folder).glob('*'+suffix+'.npz'):
        z=np.load(path)
        N=np.ones((1,1));M=np.zeros_like(N);Q=np.zeros_like(N)
        for i in range(12):
            a=z[f'A{i}'].transpose(1,0,2)
            m=np.arange(2.5,-3,-1)[:,None,None]
            def p(x):return (a.transpose(0,2,1)@x@a).sum(0)
            Q,M,N=p(Q+2*m*M+m*m*N),p(M+m*N),p(N)
        u=M.item()/N.item();var=Q.item()/N.item()-u*u
        w.writerow([folder+suffix,path.stem,z['E'],u,var])
        vals.append([float(z['E']),u,var])
    assert len(vals)==6
    print(folder,suffix,np.min(vals,0),np.max(vals,0),np.ptp(vals,axis=0))
