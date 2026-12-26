from humap import A, data, ft, hu, sites, o, np, csv, Path, itertools, seq1
o=Path('outputs/HuHF-Motif')
with open(o/'rings.csv','w',newline='') as f:
 w=csv.writer(f);w.writerow(['PDB','mouth','site','chain','aa','z_A','nearest_heavy_axis_A','atom'])
 for i in data:
  ls=[s for s in Path('work/verify'+i+'/assembly24.pdb').read_text().splitlines() if s.startswith('ATOM')]
  for num,sign in enumerate(itertools.product([-1,1],repeat=3),1):
   axis=np.array(sign)/np.sqrt(3)
   chains=sorted(data[i],key=lambda c:np.linalg.norm(np.array(next(r[2] for r in data[i][c] if r[0]==sites(i)[2]))-50*axis))[:3]
   for site in sites(i):
    for c in chains:
     L=[s for s in ls if s[21]==c and int(s[22:26])==site and s[76:78].strip()!='H']
     x=np.array([[float(s[j:j+8]) for j in [30,38,46]] for s in L]);z=x@axis;r=np.linalg.norm(x-z[:,None]*axis,axis=1);u=r.argmin()
     w.writerow([i,num,site,c,L[u][17:20],round(z[u],3),round(r[u],3),L[u][12:16].strip()])
for i in data:
 rows=[r for r in csv.DictReader(open(o/'rings.csv')) if r['PDB']==i];print(i,[round(float(np.median([float(r['nearest_heavy_axis_A']) for r in rows if int(r['site'])==n])),2) for n in sites(i)])
