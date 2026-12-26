from pathlib import Path
import subprocess,shutil
o=Path('outputs/MOLE验证/第三轮');o.mkdir(parents=True,exist_ok=True)
import os
exe=os.environ.get('HOLE_EXE','hole')
shutil.copy('work/hole2/rad/bondi.rad',o)
for i in ['7USN','7URH','8CU8']:
 (o/(i+'.pdb')).write_text(''.join(l for l in open('work/verify'+i+'/assembly24.pdb') if l.startswith('ATOM'))+'END\n')
 for seed in [137,271,419]:
  key=i+'_'+str(seed)
  inp=f'coord {i}.pdb\nradius bondi.rad\ncpoint -28.86751 -28.86751 -28.86751\ncvect -1 -1 -1\nsample 0.2\nendrad 5.0\nraseed {seed}\nsphpdb {key}.sph\n'
  (o/(key+'.inp')).write_text(inp)
  with open(o/(key+'.log'),'w') as f:subprocess.run([exe],cwd=o,input=inp,text=True,stdout=f,stderr=f,timeout=100)
  print(key,flush=True)


