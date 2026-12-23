#!/usr/bin/env python
"""Map PROPKA 3.5.1 pKa values (24-mer, protein only) onto channel geometry (delanalyse B).
Usage: python -I propka_map.py <asm.pdb> <asm.pka> <label> <ftn|huhf>
"""
import sys, re
import numpy as np
import gemmi
from scipy.spatial import cKDTree
from collections import defaultdict

pdb, pka, label, mode = sys.argv[1:5]
if mode == 'ftn':
    key3, key4, o3, o4 = 127, 162, 0, 0
else:
    key3, key4, o3, o4 = 131, 169, 4, 7
st = gemmi.read_structure(pdb)
model = st[0]
chains = [c for c in model]
resmaps = [{r.seqid.num: r for r in c} for c in chains]
cid = [c.name for c in chains]
cen = np.mean([np.array(r.find_atom('CA', '*').pos.tolist()) for rm in resmaps for r in rm.values() if r.find_atom('CA', '*')], axis=0)

def groups(P):
    t = cKDTree(P); d, idx = t.query(P, k=3)
    par = list(range(len(P)))
    def f(a):
        while par[a] != a:
            par[a] = par[par[a]]; a = par[a]
        return a
    for i in range(len(P)):
        for j in idx[i][1:3]:
            ra, rb = f(i), f(int(j))
            if ra != rb: par[ra] = rb
    comp = defaultdict(list)
    for i in range(len(P)): comp[f(i)].append(i)
    return list(comp.values())

axes = {}
for kind, key, size in (('3fold', key3, 3), ('4fold', key4, 4)):
    P, ids = [], []
    for ci, rm in enumerate(resmaps):
        if key in rm and rm[key].find_atom('CA', '*'):
            P.append(np.array(rm[key].find_atom('CA', '*').pos.tolist())); ids.append(ci)
    P = np.array(P)
    ax = []
    for g in groups(P):
        if len(g) == size:
            u = P[g].mean(0) - cen; u /= np.linalg.norm(u)
            ax.append(([ids[i] for i in g], u))
    axes[kind] = ax
    print(f'{label}: {kind} axes found {len(ax)}')

# parse PROPKA summary
vals = {}
on = False
for line in open(pka):
    if 'SUMMARY OF THIS PREDICTION' in line:
        on = True; continue
    if on:
        m = re.match(r'\s+(\S+)\s+(\d+)\s+(\S)\s+([-\d\.]+)\s+([-\d\.]+)', line)
        if m:
            vals[(m.group(3), int(m.group(2)))] = (m.group(1), float(m.group(4)), float(m.group(5)))
        elif line.strip().startswith('-----') and len(vals) > 10:
            break
print(f'{label}: parsed {len(vals)} titratable groups from PROPKA summary')

HEADA = {'ASP': ['OD1', 'OD2'], 'GLU': ['OE1', 'OE2'], 'HIS': ['CG', 'ND1', 'CD2', 'CE1', 'NE2'], 'LYS': ['NZ'],
         'ARG': ['CZ'], 'TYR': ['OH'], 'CYS': ['SG']}
def headpos(res):
    at = [np.array(a.pos.tolist()) for a in res if a.name in HEADA.get(res.name, [])]
    return np.mean(at, axis=0) if at else None

# positions of interest
pos3 = [114, 118, 119, 127, 128, 130, 131, 139]
pos4 = [158, 162, 166, 167]
def stat(kind, off, plist):
    out = {}
    for p in plist:
        arr = []
        for chs, u in axes[kind]:
            for ci in chs:
                num = p + off
                if num in resmaps[ci] and (cid[ci], num) in vals:
                    arr.append(vals[(cid[ci], num)][1])
                    nm = resmaps[ci][num].name
        if arr:
            out[f'{nm}{p}'] = f'{np.median(arr):.1f} [{min(arr):.1f}-{max(arr):.1f}]'
    return out
print(f'{label} PROPKA pKa at 3-fold positions (median [min-max] over chains):', stat('3fold', o3, pos3))
print(f'{label} PROPKA pKa at 4-fold positions:', stat('4fold', o4, pos4))

# groups with pKa in the 6.0-7.2 window, with distance to nearest axis
rows = defaultdict(list)
for (ch, num), (nm, pk, mpk) in vals.items():
    if not (6.0 <= pk <= 7.2) or nm not in HEADA:
        continue
    ci = cid.index(ch)
    hp = headpos(resmaps[ci][num])
    if hp is None:
        continue
    best = None
    for kind, ax in axes.items():
        for chs, u in ax:
            v = hp - cen; z = v @ u; rho = np.sqrt(max(v @ v - z * z, 0))
            if 30 < z < 68 and (best is None or rho < best[0]):
                best = (rho, z, kind)
    rows[(nm, num)].append((pk, best))
print(f'{label}: groups with PROPKA pKa 6.0-7.2 (residue; n chains; median pKa; closest approach to any axis [A, z, kind] for the nearest chain copy):')
out = []
for (nm, num), lst in rows.items():
    pk = np.median([x[0] for x in lst]); b = min((x[1] for x in lst if x[1]), key=lambda t: t[0], default=None)
    out.append((b[0] if b else 99, nm, num, len(lst), pk, b))
for rho, nm, num, n, pk, b in sorted(out)[:16]:
    print(f'   {nm}{num}: n={n}, pKa~{pk:.1f}, rho={b[0]:.1f}, z={b[1]:.1f}, {b[2]}' if b else f'   {nm}{num}: n={n}')
print(f'{label}: total residue positions with pKa 6.0-7.2: {len(out)}; by type:', {k: sum(1 for o in out if o[1] == k) for k in sorted({o[1] for o in out})})
