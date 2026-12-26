import csv,collections
from pathlib import Path
o=Path('outputs/FTN-stageC2')
r=list(csv.DictReader(open(o/'screen719.csv',encoding='utf-8-sig')))
assert len(r)==len(set(x['PDB'] for x in r))==719
g=collections.defaultdict(list)
for x in r:
 if x['sequence_id']:g[x['sequence_id']].append(x)
with open(o/'unique258.csv','w',newline='',encoding='utf-8-sig') as f:
 w=csv.writer(f);w.writerow(['id','status','motif','PDBs','source','sequence'])
 for k,v in g.items():w.writerow([k,v[0]['status'],v[0]['motif'],','.join(x['PDB'] for x in v),','.join(sorted(set(x['source'] for x in v))),v[0]['sequence']])
c=collections.Counter(v[0]['motif'] for v in g.values() if v[0]['motif'])
print(len(c),sum(n for k,n in c.items() if k[2:4]=='DE'),[(k,c[k]) for k in ('HENQE','HGDEE','HTDET')])
for x in r:
 if x['PDB'] in ['7USN','7URH','8CU8','3AJO','7A6A']:print(x['PDB'],x['motif'],x['status'])
