"""Run from this directory with five deposited PDB files in work/."""
from pathlib import Path
import csv
import subprocess
import sys

def run(script, *args):
    subprocess.run([sys.executable, script, *args], check=True)

def main():
    ids = ['7USN','7URH','8CU8','3AJO','7A6A']
    inputs = [Path('work')/(i+'.pdb') for i in ids]
    if not all(p.is_file() for p in inputs):
        raise SystemExit('Supply all five PDB files listed in README.md.')
    if any((Path('work')/('verify'+i)).exists() for i in ids):
        raise SystemExit('Use a fresh run directory to protect previous assemblies.')
    out = Path('outputs/FTN-3fold')
    out.mkdir(parents=True, exist_ok=True)
    channels = []
    for i,p in zip(ids,inputs):
        folder = Path('work')/('verify'+i)
        run('ferritin_pores.py',p,'--out',folder)
        with open(folder/'bottlenecks.csv') as f:
            rows = [dict(PDB=i, **r) for r in csv.DictReader(f) if r['mouth'].startswith('C3')]
        assert len(rows)==8
        channels.extend(rows)
    with open(out/'channels.csv','w',newline='') as f:
        writer = csv.DictWriter(f,fieldnames=list(channels[0]))
        writer.writeheader()
        writer.writerows(channels)
    for script in ['path.py','humap.py','fullseq.py','ringcheck.py','stageCcore.py']:
        run(script)

if __name__ == '__main__':
    main()
