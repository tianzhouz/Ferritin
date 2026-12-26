from pathlib import Path
import csv, numpy as np, Bio, itertools, hashlib,zipfile
from Bio.PDB.cealign import run_cealign
from Bio import Align
from Bio.Align import substitution_matrices
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist
o=Path('outputs/HuHF-Motif');o.mkdir(exist_ok=True)
ft=['7USN','7URH','8CU8'];hu=['3AJO','7A6A']
A=Align.PairwiseAligner(mode='global',substitution_matrix=substitution_matrices.load('BLOSUM62'),open_gap_score=-10,extend_gap_score=-.5)
def sites(i):return [114,118,127,130,131] if i in ft else [118,122,131,134,135]
def read(i):
 d={}
 for l in Path('work/verify'+i+'/assembly24.pdb').read_text().splitlines():
  if l.startswith('ATOM') and l[12:16].strip()=='CA':
   d.setdefault(l[21],[]).append((int(l[22:26]),seq1(l[17:20]),[float(l[j:j+8]) for j in (30,38,46)]))
 assert len(d)==24
 return d
data={i:read(i) for i in ft+hu}
def mapping(a,b,ia,ib):
 x,y=[np.array([t[2] for t in z]) for z in (a,b)]
 al=A.align(''.join(t[1] for t in a),''.join(t[1] for t in b))[0]
 seq={j:k for j,k in zip(*al.indices) if min(j,k)>=0}
 paths=run_cealign(x.tolist(),y.tolist(),8,30)
 best=1e5
 for path in paths:
  if path.length!=paths[0].length and best<1e5:break
  pairs=[(j,k) for j,k in zip(*path.path) if a[j][0] not in sites(ia) and b[k][0] not in sites(ib)]
  j,k=np.array(pairs).T
  for _ in range(3):
   cx=x[j].mean(0);cy=y[k].mean(0);u,s,v=np.linalg.svd((x[j]-cx).T@(y[k]-cy));rot=u@np.diag([1,1,np.sign(np.linalg.det(u@v))])@v
   aligned=(x-cx)@rot+cy;ds=np.linalg.norm(aligned[j]-y[k],axis=1)
   keep=ds<=3
   if keep.all():break
   if keep.sum()<80 or _==2:break
   j,k=j[keep],k[keep]
  rms=np.sqrt(np.mean(ds**2))
  if len(ds)>=80 and rms<best:best=rms;D=cdist(aligned,y);N=len(ds)
 assert best<2.0,(ia,ib,best)
 return {a[t][0]:(b[seq[t]][0] if t in seq else None,b[k][0],a[t][1],b[k][1],D[t,k],np.partition(D[t],1)[1],N,best) for t,k in enumerate(D.argmin(1))}
if __name__ == '__main__':
 rows=[]
 for i,h in itertools.product(ft,hu):
  for c in data[i]:
   a,b=data[i][c],data[h][c]
   f=mapping(a,b,i,h);r=mapping(b,a,h,i)
   for src,dst,m,back in [(i,h,f,r),(h,i,r,f)]:
    for n,target in zip(sites(src),sites(dst)):
     j,k,aa,bb,d,d2,N,rms=m[n]
     rows.append(dict(source=src,destination=dst,chain=c,source_site=n,aa=aa,seq_site=j,struct_site=k,struct_aa=bb,expected=target,CA_A=round(d,4),second_CA_A=round(d2,4),fit_count=N,core_rms_A=round(rms,4),pass_check=(j==k==target and back[k][:2]==(n,n))))
  print(i,h,flush=True)
 with open(o/'mapping.csv','w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
 print(Bio.__version__,len(rows),sum(x['pass_check'] for x in rows),max(x['CA_A'] for x in rows),min(x['second_CA_A']-x['CA_A'] for x in rows))
 print([x for x in rows if not x['pass_check']][:2])
