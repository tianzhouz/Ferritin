"""Koordinasjonsgeometri rundt Fe i kjede A og retningen til den ledige koordinasjonsposisjonen (kun lesing).
Bruk: python -I vacancy.py <cif.gz> <kjede> <cx> <cy> <cz> [altloc]
"""
import sys, math
import numpy as np, gemmi
path, ch = sys.argv[1], sys.argv[2]
c0 = np.array([float(x) for x in sys.argv[3:6]])
alt = sys.argv[6] if len(sys.argv) > 6 else 'A'
st = gemmi.read_structure(path); st.setup_entities(); m = st[0]
cell = st.cell
ns = gemmi.NeighborSearch(m, cell, 5).populate()
fe = [(r, r[0]) for r in m[ch] if r.name == 'FE'][0][1]
fp = np.array(fe.pos.tolist())
res = {r.seqid.num: r for r in m[ch] if r.het_flag == 'A'}
lig = []
for mk in ns.find_atoms(fe.pos, '\0', radius=2.9):
    cra = mk.to_cra(m)
    if cra.atom.element.name in ('O', 'N') and cra.atom.altloc in ('\0', alt):
        # naermeste bilde-posisjon
        im = cell.find_nearest_image(fe.pos, cra.atom.pos, gemmi.Asu.Any)
        d = im.dist()
        if d < 2.7:
            p = np.array(cell.orthogonalize(cell.fractionalize(cra.atom.pos).__class__(*[0, 0, 0])).tolist()) if False else None
            pos = fe.pos  # plassholder
            # bruk symmetri-bilde via NearestImage: finn posisjon
            frac = cell.fractionalize(cra.atom.pos)
            sym = cell.images[im.sym_idx - 1] if im.sym_idx > 0 else None
            q = cell.find_nearest_pbc_position(fe.pos, cra.atom.pos, im.sym_idx) if hasattr(cell, 'find_nearest_pbc_position') else cra.atom.pos
            lig.append((d, f"{cra.residue.name}{cra.residue.seqid.num}:{cra.atom.name}", np.array(q.tolist())))
lig.sort(key=lambda t: t[0])
U = np.array([(p - fp) / np.linalg.norm(p - fp) for _, _, p in lig])
print(f"{st.name} {ch}: Fe occ {fe.occ:.2f}; ligander <2.7 A: " + ', '.join(f"{n} {d:.2f}" for d, n, _ in lig))
s = U.sum(0); mag = np.linalg.norm(s)
v = -s / mag if mag > 1e-6 else None
print(f"   |sum enhetsvektorer| = {mag:.2f} (0 = balansert, ~1.7-2.2 = typisk 5-koordinert, ~2.5-3 = 4-koordinert)")
cav = (c0 - fp) / np.linalg.norm(c0 - fp)
nd2 = res[106].find_atom('ND2', alt) or res[106].find_atom('ND2', '*')
od1 = res[106].find_atom('OD1', alt) or res[106].find_atom('OD1', '*')
ang = lambda a, b: math.degrees(math.acos(np.clip(np.dot(a, b), -1, 1)))
dn = (np.array(nd2.pos.tolist()) - fp); dn /= np.linalg.norm(dn)
glu57 = np.mean([np.array(a.pos.tolist()) for a in res[57] if a.name in ('OE1', 'OE2')], axis=0) - fp
glu57 /= np.linalg.norm(glu57)
if v is not None:
    print(f"   vakanse-retning: vinkel mot Fe->hulrom {ang(v, cav):.0f} gr; mot Fe->Asn106 ND2 {ang(v, dn):.0f} gr; mot Fe->Glu57 karboksylat {ang(v, glu57):.0f} gr")
print(f"   vinkel Fe->ND2 vs Fe->hulrom {ang(dn, cav):.0f} gr; vs Fe->Glu57 {ang(dn, glu57):.0f} gr")
for (d, n, p), u in zip(lig, U):
    print(f"   vinkel ND2-Fe-{n}: {ang(dn, u):.0f}")
