from pathlib import Path
import numpy as np,re,json,csv,shutil
o=Path('outputs/MOLE验证/第三轮');m=o.parent
old=list(csv.DictReader(open('outputs/FTN-path/results.csv')))
w=csv.writer(open(o/'comparison.csv','w',encoding='utf-8-sig',newline=''));w.writerow(['PDB','method','seed','radius_A','axial_A','offset_A','max_offset_44_55_A','nearest_heavy_atom','difference_vs_previous_A'])
for i in ['7USN','7URH','8CU8']:
 for file in m.glob(i+'_length*'):shutil.copy(file,o)
 l=[s for s in (o/(i+'.pdb')).read_text().splitlines() if s.startswith('ATOM')]
 xyz=np.array([[float(s[j:j+8]) for j in (30,38,46)] for s in l])
 base=float(next(r['fine'] for r in old if r['PDB']==i and r['mouth']=='C3_01'))
 w.writerow([i,'previous','',base])
 for mode in ['retry','length',137,271,419]:
  if isinstance(mode,str):
   t=json.loads((m/(i+'_'+mode+'_result.json')).read_text())['Channels']['Tunnels'][0]['Profile'];a=np.array([[s[k] for k in ['X','Y','Z','Radius']] for s in t]);v=a[:,3].min()
  else:
   f=o/f'{i}_{mode}.log';s=f.read_text();assert 'normal completion' in s;v=float(re.search(r'Rmin=\s*([0-9.]+)',s)[1])
   a=np.array([[float(t[j:j+8]) for j in [30,38,46]]+[float(t[54:60])] for t in f.with_suffix('.sph').read_text().splitlines() if t.startswith('ATOM') and '-888' not in t[:27]])
  p=a[:,:3];z=-p.sum(1)/np.sqrt(3);r=np.linalg.norm(p-p.mean(1)[:,None],axis=1);j=a[:,3].argmin()
  if isinstance(mode,int):
   order=z.argsort();z=z[order];p=p[order];zz=float(next(line.split()[0] for line in s.splitlines() if len(line.split())>=5 and line.split()[1]==format(v,".5f") and ("sampled" in line or "mid-point" in line)))
   pt=np.array([np.interp(zz,z,c) for c in p.T]);p=np.vstack([p,pt]);z=np.append(z,zz);r=np.linalg.norm(p-p.mean(1)[:,None],axis=1);j=-1
  b=l[np.linalg.norm(xyz-p[j],axis=1).argmin()]
  rec=[i,'MOLE' if isinstance(mode,str) else 'HOLE',mode,v,round(float(z[j]),2),round(float(r[j]),2),round(float(max(r[(z>=44)&(z<=55)])),2),b[12:26].strip(),round(v-base,5)]
  w.writerow(rec);print(rec)

