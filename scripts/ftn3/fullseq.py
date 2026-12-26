from humap import A, data, ft, hu, sites, o, np, csv, Path, itertools, seq1
seq={};idx={}
for i in data:
 seq[i]=seq1(''.join(l[19:].strip().replace(' ','') for l in Path('work/'+i+'.pdb').read_text().splitlines() if l.startswith('SEQRES') and l[11]=='A'))
 a=data[i]['A'];al=A.align(''.join(t[1] for t in a),seq[i])[0]
 idx[i]={a[j][0]:k for j,k in zip(*al.indices) if min(j,k)>=0}
 print(i,len(seq[i]),[(n,int(idx[i][n])+1,seq[i][idx[i][n]]) for n in sites(i)])
with (o/'seqres.csv').open('w',newline='') as f:
 w=csv.writer(f);w.writerow(['source','target','gap_open','source_site','expected','all_optimal_targets','n_optimal'])
 for i,h in itertools.product(ft,hu):
  for a,b in [(i,h),(h,i)]:
   for gap in [-10,-12,-15]:
    A.open_gap_score=gap
    als=A.align(seq[a],seq[b]);rev={k:j for j,k in idx[b].items()}
    vals=[]
    for n,m in zip(sites(a),sites(b)):
     v=sorted(set(str(rev.get(dict(zip(*al.indices))[idx[a][n]],'gap')) for al in als))
     vals.append('/'.join(v));w.writerow([a,b,gap,n,m,vals[-1],len(als)])
    print(a,b,gap,vals,len(als))
r=list(csv.DictReader(open(o/'mapping.csv')));print('structure',sum(x['struct_site']==x['expected'] for x in r))
