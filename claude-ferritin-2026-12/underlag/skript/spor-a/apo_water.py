"""Vann i ND2-posisjonen: superponer HuHF-kjeder (7A6A, apo, kryo-EM 1,15 A) paa 7URH A og mal naermeste vann (kun lesing).
Bruk: python -I apo_water.py <7urh.cif.gz> <7a6a.cif.gz>
"""
import sys, math
import numpy as np, gemmi

def kabsch(P, Q):
    Pc, Qc = P.mean(0), Q.mean(0)
    U, S, Vt = np.linalg.svd((P - Pc).T @ (Q - Qc))
    d = np.sign(np.linalg.det(U @ Vt)); D = np.diag([1, 1, d])
    R = (U @ D @ Vt).T
    return R, Pc, Qc

s7 = gemmi.read_structure(sys.argv[1]); s7.setup_entities(); m7 = s7[0]
sh = gemmi.read_structure(sys.argv[2]); sh.setup_entities(); mh = sh[0]
cA = m7['A']
ca7 = {r.seqid.num: np.array(r.find_atom('CA', '*').pos.tolist()) for r in cA if r.het_flag == 'A' and r.find_atom('CA', '*')}
fe = [np.array(r[0].pos.tolist()) for r in cA if r.name == 'FE'][0]
res7 = {r.seqid.num: r for r in cA if r.het_flag == 'A'}
nd2 = np.array(res7[106].find_atom('ND2', '*').pos.tolist()); od1 = np.array(res7[106].find_atom('OD1', '*').pos.tolist())
near = [n for n, p in ca7.items() if np.linalg.norm(p - fe) < 14]
# alle vann i 7A6A (alle kjeder), alle posisjoner i en liste per kjede
allw = [(ch.name, np.array(r[0].pos.tolist())) for ch in mh for r in ch if r.name == 'HOH']
print(f"7A6A: {len(allw)} vann totalt; {len(mh)} kjeder; {len(near)} CA-par (7URH A CA innen 14 A av Fe)")
out = []
for ch in mh:
    ca = {r.seqid.num - 4: np.array(r.find_atom('CA', '*').pos.tolist()) for r in ch if r.het_flag == 'A' and r.find_atom('CA', '*')}
    ns = [n for n in near if n in ca]
    if len(ns) < 50: continue
    P = np.array([ca[n] for n in ns]); Q = np.array([ca7[n] for n in ns])
    R, Pc, Qc = kabsch(P, Q)
    t = lambda x: (x - Pc) @ R.T + Qc
    rms = math.sqrt(np.mean(np.sum((((P - Pc) @ R.T) + Qc - Q) ** 2, axis=1)))
    # kun vann nær denne kjedens FC (innen 12 A av 7URH-Fe i transformert ramme)
    best = (9e9, None)
    wl = []
    for cn, w in allw:
        wt = t(w)
        if np.linalg.norm(wt - fe) < 8.0:
            wl.append((np.linalg.norm(wt - nd2), np.linalg.norm(wt - od1), np.linalg.norm(wt - fe)))
    wl.sort()
    v = [r for r in ch if r.seqid.num == 110][0]
    cg1 = np.array(v.find_atom('CG1', '*').pos.tolist()); cg2 = np.array(v.find_atom('CG2', '*').pos.tolist())
    out.append((ch.name, rms, wl[0] if wl else None, np.linalg.norm(t(cg1) - nd2), np.linalg.norm(t(cg2) - nd2)))
for o in out:
    w = o[2]
    ws = f"naermeste vann: til 7URH-ND2 {w[0]:.2f}, til OD1 {w[1]:.2f}, til Fe {w[2]:.2f}" if w else "ingen vann innen 8 A av Fe"
    print(f"  kjede {o[0]}: CA-RMSD {o[1]:.2f}; Val110 CG1/CG2 til ND2 {o[3]:.2f}/{o[4]:.2f}; {ws}")
d = [o[2][0] for o in out if o[2]]
print(f"n kjeder {len(out)}; med vann innen 1,5 A fra ND2-posisjonen: {sum(x < 1.5 for x in d)}; innen 2,0 A: {sum(x < 2.0 for x in d)}; median avstand {np.median(d):.2f}")
