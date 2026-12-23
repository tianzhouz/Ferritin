"""Minste tungatomavstand fra metall (Fe/Mg, kjede A) til utvalgte rester (sidekjede og alle atomer), med krystallsymmetri.
Bruk: python -I block_dist.py <cif.gz> <offset 0|4> <FE|MG> <kjede> r1,r2,...  (rest-nummer i FTN-numrering)
"""
import sys
import numpy as np, gemmi
path, off, metal, ch = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4]
resn = [int(x) for x in sys.argv[5].split(',')]
st = gemmi.read_structure(path); st.setup_entities(); m = st[0]
cell = st.cell
if cell.a < 5:  # degenerert celle (kryo-EM): flytt til stor P1-boks
    pass
mt = [r[0] for r in m[ch] if r.name == metal][0]
pos0 = mt.pos
back = {r.seqid.num: r for r in m[ch] if r.het_flag == 'A'}
bb = ('N', 'CA', 'C', 'O')
print(f"{st.name} {ch}: {metal} occ {mt.occ:.2f}  (rest-nummer i fil = FTN + {off})")
for n in resn:
    r = back.get(n + off)
    if r is None:
        print(f"  {n}: ikke i modell"); continue
    best_all = (9e9, None); best_sc = (9e9, None); cb = None
    for a in r:
        if cell.a > 5:
            d = cell.find_nearest_image(pos0, a.pos, gemmi.Asu.Any).dist()
        else:
            d = pos0.dist(a.pos)
        if d < best_all[0]: best_all = (d, a.name + (('/' + a.altloc) if a.altloc != '\0' else ''))
        if a.name not in bb and d < best_sc[0]: best_sc = (d, a.name + (('/' + a.altloc) if a.altloc != '\0' else ''))
        if a.name == 'CB':
            cb = d
    sc = f"{best_sc[0]:.1f} ({best_sc[1]})" if best_sc[1] else '-'
    print(f"  {r.name}{n}(fil {n+off}): min alle atomer {best_all[0]:.1f} ({best_all[1]}); min sidekjede {sc}; CB {cb if cb is None else round(cb,1)}")
