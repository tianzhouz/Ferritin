import numpy as np,csv
from scipy.spatial import cKDTree
from scipy.ndimage import maximum_filter
from pathlib import Path
o=Path('outputs/FTN-path');o.mkdir(exist_ok=True)
def save(n,rows):
 with (o/n).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def solve(h):
 m=round(3/h);r=np.arange(-m,m+1)*h;z=np.arange(35,60+h/2,h)
 x,y=np.meshgrid(r,r);xy=np.c_[x.ravel(),y.ravel()];valid=np.linalg.norm(xy,axis=1)<=3
 pts=np.c_[np.tile(xy[valid],(len(z),1)),np.repeat(z,valid.sum())]
 g=np.full((len(z),len(valid)),-100.)
 g[:,valid]=np.minimum.reduce([cKDTree(a[rr==v]).query(pts)[0]-v for v in set(rr)]).reshape(len(z),-1)
 g=g.reshape(-1,len(r),len(r))
 for j in range(1,len(z)):g[j]=np.minimum(g[j],maximum_filter(g[j-1],3))
 k=l=m;path=[]
 for j in reversed(range(len(z))):
  path.append([r[l],r[k],z[j]])
  if j:
   idx=[(u,v) for u in range(max(k-1,0),min(k+2,len(r))) for v in range(max(l-1,0),min(l+2,len(r)))]
   k,l=max(idx,key=lambda t:(g[j-1][t],-((t[0]-m)**2+(t[1]-m)**2)))
 p=np.array(path[::-1]);b=np.diff(p,axis=0);d=a[:,None,:]-p[:-1]
 t=np.clip(np.einsum('ijk,jk->ij',d,b)/(b*b).sum(1),0,1)
 dist=np.linalg.norm(d-t[:,:,None]*b,axis=2)-rr[:,None]
 u,v=np.unravel_index(dist.argmin(),dist.shape)
 return dist[u,v],labels[u],p
rows=[];paths=[]
for row in csv.DictReader(open('outputs/FTN-3fold/channels.csv',encoding='utf-8-sig')):
 i=row['PDB'];name=row['mouth']
 if name=='C3_01':
  lines=[l for l in Path('work/verify'+i+'/assembly24.pdb').read_text().splitlines() if l.startswith('ATOM')]
  xyz=np.array([[float(l[j:j+8]) for j in (30,38,46)] for l in lines]);rad=np.array([dict(C=1.7,N=1.55,O=1.52,S=1.8,SE=1.9)[l[76:78].strip()] for l in lines])
  lab=np.array([l[21]+'/'+l[17:20]+l[22:26].strip()+'/'+l[12:16].strip() for l in lines])
 n=np.sign([float(row[k]) for k in ('ux','uy','uz')])/np.sqrt(3);e=np.cross(n,[1,0,0]);e/=np.linalg.norm(e);rot=np.array([e,np.cross(n,e),n])
 q=xyz@rot.T;mask=(np.linalg.norm(q[:,:2],axis=1)<12)&(q[:,2]>26)&(q[:,2]<69)
 a=q[mask];rr=rad[mask];labels=lab[mask]
 c,_,_=solve(.25);f,L,p=solve(.125);base=float(row['signed_clearance_A'])
 if f<base-0.001:p[:,:2]=0;f=base;L=row['limiting_atom']
 rows.append(dict(PDB=i,mouth=name,axis=base,coarse=round(c,5),fine=round(f,5),delta=round(abs(f-c),5),atom=L,max_shift=round(np.linalg.norm(p[:,:2],axis=1).max(),4)))
 for (x,y,z),(X,Y,Z) in zip(p,p@rot):paths.append(dict(PDB=i,mouth=name,z=z,x=x,y=y,X=X,Y=Y,Z=Z))
 if name=='C3_08':print(i,min(t['fine'] for t in rows[-8:]),max(t['fine'] for t in rows[-8:]),flush=True);save('results.csv',rows);save('paths.csv',paths)
