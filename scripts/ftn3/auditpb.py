import csv,numpy as np
from scipy.ndimage import map_coordinates
from pathlib import Path
o=Path('outputs/FTN-audit')
o.mkdir(parents=True,exist_ok=True)
ps=list(csv.DictReader(open('outputs/FTN-path/paths.csv')))
def save(n,r):
 with open(o/n,'w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=r[0]);w.writeheader();w.writerows(r)
out=[];near=[];profs=[]
for mode in ['pb','eps4','focus','standard']:
 for i in ['7USN','7URH','8CU8','3AJO','7A6A']:
  d=Path('work/'+mode+i)
  if not (d/'potential.dx').exists() or not 'Thanks for using APBS' in (d/('apbs.log' if mode=='pb' else 'log')).read_text(errors='ignore'):continue
  header,B=(d/'potential.dx').read_bytes().split(b'data follows',1)
  h=header.decode().splitlines();org=np.array(h[5].split()[1:],float);step=float(h[6].split()[1])
  g=np.fromstring(B,count=129**3,sep=' ').reshape((129,)*3)
  p=np.array([[s[k] for k in 'XYZ'] for s in ps if s['PDB']==i],float).reshape(8,-1,3);z=np.arange(35,60.01,.125)
  if mode=='focus':p=p[:1]
  q=(p-org)/step;assert q.min()>0 and q.max()<128
  vals=map_coordinates(g,q.transpose(2,0,1),order=1)
  if mode=='pb':
   lines=[l.split() for l in (d/'protein.pqr').read_text().splitlines() if l.startswith('ATOM')]
   xyz=np.array([l[6:9] for l in lines],float)
   for k,y in enumerate(vals):
    j=np.argmin(np.median(vals,0))
    for flag,t in [('median_depth',j),('individual_min',np.argmin(y))]:
     dist=np.linalg.norm(xyz-p[k,t],axis=1);l=next(u for u in dist.argsort() if not lines[u][2].startswith('H'))
     near.append(dict(PDB=i,mouth=k+1,kind=flag,z=z[t],potential=round(y[t],3),nearest_heavy='/'.join(lines[l][2:6]),distance_A=round(dist[l],3),to_118_A=round(min(dist[m] for m,s in enumerate(lines) if s[5]=='118' and not s[2].startswith('H')),3)))
  for k,y in [('C3_01',vals[0])]+([('median8',np.median(vals,0))] if mode!='focus' else []):
   a=(z>=44)&(z<=55);j=np.argmin(y)
   out.append(dict(mode=mode,PDB=i,group=k,min_kTe=round(y[j],3),z_A=z[j],mean44_55=round(y[a].mean(),3),at47_125=round(y[97],3)))
   for t,v,grad in zip(z,y,np.gradient(y,z)):profs.append(dict(mode=mode,PDB=i,group=k,z=t,kTe=round(v,4),dphi_dz=round(grad,4)))
save('sensitivity.csv',out);save('location.csv',near);save('profiles.csv',profs)

