from pathlib import Path
import csv, itertools, numpy as np,matplotlib.pyplot as plt
o=Path('outputs/FTN-stageC/core');o.mkdir(parents=True,exist_ok=True)
def read(name):return list(csv.DictReader(open('outputs/'+name,encoding='utf-8-sig')))
def save(name,rows):
 with (o/name).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
R=read('HuHF-Motif/rings.csv')
P=read('FTN-path/results.csv');Q=read('FTN-path/paths.csv');C=read('FTN-3fold/channels.csv')
M={'7USN':('FTN-1','HENQE',118),'7URH':('FTN-2','HGDEE',118),'8CU8':('FTN-2','HGDEE',118),'3AJO':('HuHF','HTDET',122),'7A6A':('HuHF K86Q','HTDET',122)}
rows=[];summary=[]
for i,(name,motif,site) in M.items():
 ls=[l for l in Path('work/verify'+i+'/assembly24.pdb').read_text().splitlines() if l.startswith('ATOM')]
 x=np.array([[float(l[j:j+8]) for j in [30,38,46]] for l in ls]);rad=np.array([dict(C=1.7,N=1.55,O=1.52,S=1.8,SE=1.9)[l[76:78].strip()] for l in ls])
 for k,sg in enumerate(itertools.product([-1,1],repeat=3),1):
  key='C3_%02d'%k
  def subset(a):return [r for r in a if r['PDB']==i and r['mouth']==key]
  c,=subset(C);p,=subset(P);end=subset(Q)[-1]
  rr=[r for r in R if r['PDB']==i and int(r['mouth'])==k and int(r['site'])==site]
  assert len(set(r['chain'] for r in rr))==3
  n=np.array(sg)/np.sqrt(3)
  assert np.allclose(n,[float(c[u]) for u in ('ux','uy','uz')]) and np.allclose(n*60,[float(end[u]) for u in 'XYZ'])
  t=np.clip(x@n,60,65);d=np.linalg.norm(x-t[:,None]*n,axis=1)-rad;j=d.argmin();l=ls[j]
  a=np.array([float(r['nearest_heavy_axis_A']) for r in rr]);z=[float(r['z_A']) for r in rr]
  rows.append(dict(PDB=i,construct=name,motif=motif,mouth=key,entry_site=site,entry_chains=''.join(r['chain'] for r in rr),entry_three_chain_median_A=np.median(a),entry_closest_A=min(a),entry_z_min_A=min(z),entry_z_max_A=max(z),extension_clearance_A=round(d[j],5),extension_z_A=round(t[j],4),extension_atom=l[21]+'/'+l[17:20]+l[22:26].strip()+'/'+l[12:16].strip(),inner_path_A=float(p['fine']),inner_atom=p['atom'],extended_path_A=round(min(d[j],float(p['fine'])),5)))
 a=dict(PDB=i,construct=name,motif=motif)
 for key in ['entry_three_chain_median_A','extension_clearance_A','inner_path_A','extended_path_A']:
  vals=[r[key] for r in rows[-8:]]
  for fun in [np.min,np.median,np.max]:a[key+'_'+fun.__name__]=round(float(fun(vals)),6)
 summary.append(a)
 print(i,[(k,v) for k,v in a.items() if 'median' in k],min(r['extension_clearance_A']-r['inner_path_A'] for r in rows[-8:]))
save('paired_channels.csv',rows);save('model_summary.csv',summary)
fig,ax=plt.subplots(1,2,figsize=(10.8,4.4),sharey=True)
colors=['#B5422A','#006B63','#006B63','#235691','#235691']
for j,(k,title,xlab) in enumerate([('entry_three_chain_median_A','A   Position of entry residues','Heavy-atom centre to axis (Å)'),('extension_clearance_A','B   Entrance clearance','Minimum clearance at 60–65 Å (Å)')]):
 a=ax[j]
 for idx,i in enumerate(M):
  rr=[r for r in rows if r['PDB']==i];x=[r[k] for r in rr];y=[r['inner_path_A'] for r in rr]
  a.scatter(x,y,facecolors='none',edgecolors=colors[idx],s=40,linewidth=1)
  a.scatter(np.median(x),np.median(y),color=colors[idx],marker='D',s=26)
  a.annotate(i,(np.median(x),np.median(y)),xytext=[(8,6),(-37,-15),(-39,10),(9,0),(8,6)][idx],textcoords='offset points',color=colors[idx],weight='bold')
 a.set_title(title,loc='left',weight='bold',fontsize=12,pad=12);a.set_xlabel(xlab);a.grid(alpha=.15);a.spines[['top','right']].set_visible(False);a.set_ylim(.55,1.48);a.margins(x=.15)
ax[0].set_ylabel('Off-axis bottleneck radius at 35–60 Å (Å)')
fig.text(.09,.04,'Open circles: eight channels per structure, with overlap.   Diamonds: per-structure medians.   7A6A: K86Q control.',fontsize=9)
fig.subplots_adjust(left=.09,right=.98,bottom=.22,top=.89,wspace=.10)
for ext in ['png','pdf']:fig.savefig(o/('entry_vs_pore.'+ext),dpi=260)
