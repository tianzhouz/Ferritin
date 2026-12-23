"""Radiell geometri rundt ferroksidasesenteret i hel kapsel (kun lesing).

Bruk: python -I site_geometry.py <hel kapsel .cif.gz (8CU8)> <rest1> [rest2 ...]
Per rest: sidekjedens funksjonelle gruppe (tyngdepunkt av sidekjede-tungatomer bortenfor CB; for Asn/Gln O/N-atomer,
for Asp/Glu karboksylat-O), regnet mot kjedens Fe. Altlocs: bare første konformer (blank eller 'A').
Δr = r(gruppe) - r(Fe): negativ = nærmere hulrommet (kapselsenteret) enn Fe, positiv = lenger ut.
cos(vinkel) = enhetsvektor Fe->gruppe · enhetsvektor Fe->kapselsenter (+1 = rett mot hulrommet).
d3/d4 = avstand fra gruppen til egen trefolds-/firefoldsakse. Verdier er gjennomsnitt over 24 kjeder (± standardavvik).
"""
import sys
import numpy as np
import gemmi
from scipy.spatial import cKDTree

FUNC = {'ASN': ('OD1', 'ND2'), 'GLN': ('OE1', 'NE2'), 'ASP': ('OD1', 'OD2'), 'GLU': ('OE1', 'OE2'),
        'LYS': ('NZ',), 'ARG': ('NH1', 'NH2', 'NE'), 'HIS': ('ND1', 'NE2'), 'TYR': ('OH',), 'PHE': ('CZ',),
        'THR': ('OG1',), 'SER': ('OG',)}


def main():
    path = sys.argv[1]
    wanted = [int(x) for x in sys.argv[2:]]
    st = gemmi.read_structure(path)
    chains = []
    for ch in st[0]:
        res, fe = {}, None
        for r in ch:
            if r.name == 'FE':
                fe = np.array(r[0].pos.tolist())
            elif r.het_flag == 'A':
                d = {}
                for a in r:
                    if a.altloc in ('\0', 'A', ' '):
                        d[a.name] = np.array(a.pos.tolist())
                res[r.seqid.num] = (r.name, d)
        if len(res) > 100 and fe is not None:
            chains.append((res, fe))
    allca = np.array([d['CA'] for res, _ in chains for (_, d) in res.values() if 'CA' in d])
    c = allca.mean(axis=0)
    ca118 = np.array([res[118][1]['CA'] for res, _ in chains])
    ca158 = np.array([res[158][1]['CA'] for res, _ in chains])
    t3, t4 = cKDTree(ca118), cKDTree(ca158)

    def perp(x, u):
        v = x - c
        return float(np.linalg.norm(v - (v @ u) * u)), float(v @ u)

    stats = {}
    fe_r, fe_d3, fe_d4 = [], [], []
    for k, (res, fe) in enumerate(chains):
        _, i3 = t3.query(ca118[k], k=3)
        _, i4 = t4.query(ca158[k], k=4)
        u3 = ca118[i3].mean(axis=0) - c; u3 /= np.linalg.norm(u3)
        u4 = ca158[i4].mean(axis=0) - c; u4 /= np.linalg.norm(u4)
        fe_r.append(np.linalg.norm(fe - c)); fe_d3.append(perp(fe, u3)[0]); fe_d4.append(perp(fe, u4)[0])
        to_c = (c - fe) / np.linalg.norm(c - fe)
        for n in wanted:
            if n not in res:
                continue
            rn, d = res[n]
            names = FUNC.get(rn)
            pts = [d[a] for a in names if names and a in d]
            if not pts:
                pts = [v for a, v in d.items() if a not in ('N', 'C', 'O', 'CA', 'CB')] or [d['CA']]
            g = np.mean(pts, axis=0)
            v = g - fe
            stats.setdefault(n, {'name': rn, 'dr': [], 'dFe': [], 'cos': [], 'd3': [], 'd4': [], 'r': []})
            s = stats[n]
            s['dr'].append(np.linalg.norm(g - c) - np.linalg.norm(fe - c))
            s['dFe'].append(np.linalg.norm(v))
            s['cos'].append(float((v / np.linalg.norm(v)) @ to_c))
            s['d3'].append(perp(g, u3)[0]); s['d4'].append(perp(g, u4)[0])
            s['r'].append(np.linalg.norm(g - c))
    f = lambda a: f"{np.mean(a):6.1f}±{np.std(a):.1f}"
    print(f"kjeder: {len(chains)}; Fe: r = {f(fe_r)} Å, d(3-fold) = {f(fe_d3)} Å, d(4-fold) = {f(fe_d4)} Å")
    print("rest      r(gruppe)   Δr(ut-inn)    d(Fe)       cos(Fe→gr, Fe→senter)   d(3-fold)    d(4-fold)")
    for n in wanted:
        if n in stats:
            s = stats[n]
            print(f"{s['name']}{n:<4} {f(s['r'])}  {f(s['dr'])}  {f(s['dFe'])}   {np.mean(s['cos']):+.2f}±{np.std(s['cos']):.2f}      {f(s['d3'])}  {f(s['d4'])}")


if __name__ == '__main__':
    main()
