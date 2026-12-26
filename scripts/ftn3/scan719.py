from pathlib import Path
import json,csv,hashlib,collections,itertools,zipfile
from Bio import Align
from Bio.Align import substitution_matrices
o=Path('outputs/FTN-stageC2');d=Path('work/seqC')
o.mkdir(parents=True,exist_ok=True)
def proteins(t):return [a for a in t['polymer_entities'] or [] if a['entity_poly']['type'].startswith('polypeptide')]
def seq(a):return a['entity_poly']['pdbx_seq_one_letter_code_can']
def load(i):return json.loads((d/(i+'.json')).read_text(encoding='utf-8-sig'))
refs=[(seq(proteins(load(i))[0]),[117,121,130,133,134] if i=='3AJO' else [112,116,125,128,129]) for i in ['3AJO','7USN','7URH']]
print([''.join(s[j] for j in p) for s,p in refs])
A=Align.PairwiseAligner(mode='global',substitution_matrix=substitution_matrices.load('BLOSUM62'),extend_gap_score=-.5)
def motif(s):
 if set(s)-set('ACDEFGHIKLMNPQRSTVWY'):return 'nonstandard',''
 combos=set()
 for ref,idx in refs:
  for gap in [-10,-12,-15]:
   A.open_gap_score=gap
   for n,al in enumerate(A.align(ref,s)):
    if n>=128:return 'many_ties',''
    combos.add(tuple(al.indices[1,al.indices[0]==k][0] for k in idx))
 if len(combos)>1:return 'ambiguous',''
 u=next(iter(combos))
 if min(u)<0:return 'gap',''
 return 'stable',''.join(s[j] for j in u)
group={};rows=[]
for p in sorted(d.glob('*.json')):
 i=p.stem;t=load(i);ps=proteins(t);ass=[]
 for a in t['assemblies'] or []:
  v=a['rcsb_assembly_info'] or {}
  if v.get('polymer_entity_instance_count_protein')==24 and v.get('polymer_entity_count_protein')==1:ass.append(a['rcsb_id'])
 row=[i,','.join(ass),len(ps)]
 if ass and len(ps)==1:
  s=seq(ps[0]);species=','.join(sorted(set(x['ncbi_scientific_name'] or '?' for x in ps[0]['rcsb_entity_source_organism'] or [])))
  if s not in group:group[s]=[hashlib.sha256(s.encode()).hexdigest()[:16],*motif(s)]
  row+=group[s]+[species,s]
 else:row+=['','multi_entity' if ass else 'no_match','','','']
 rows.append(row)
with open(o/'screen719.csv','w',newline='',encoding='utf-8-sig') as f:
 w=csv.writer(f);w.writerow(['PDB','assemblies','protein_entities','sequence_id','status','motif','source','sequence']);w.writerows(rows)
with zipfile.ZipFile(o/'RCSB.zip','w',zipfile.ZIP_DEFLATED) as z:
 for p in d.glob('*.json'):z.write(p,p.name)
print(collections.Counter(r[4] for r in rows),len(group),collections.Counter(x[1] for x in group.values()),collections.Counter(x[2] for x in group.values()).most_common(12))
