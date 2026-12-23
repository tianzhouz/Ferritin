#!/usr/bin/env python
"""Light ring/axis geometry check on deposited ferritin 24-mers (delanalyse B).

Usage: python -I rings.py <cif.gz> <label> <ftn|huhf> <outdir>

Builds assembly 1 with gemmi (falls back to ASU if it already holds 24 chains),
finds the 8 threefold and 6 fourfold axes from CA positions of one key residue,
and reports (own simple geometry, NOT the project pipeline):
  - on-axis free-sphere radius profile minimum (hard spheres, Bondi-like radii)
  - ring metrics at selected positions (z along axis from cage centre, radial
    distance of side-chain head atoms, closest approach, O...O between neighbours)
  - ions / heteroatoms within 8 A of an axis
  - titratable-residue census in a cylinder around each axis
  - min heavy-atom radial distance to own axis for selected residues
"""
import sys, json
import numpy as np
import gemmi
from scipy.spatial import cKDTree

VDW = {'C': 1.70, 'N': 1.55, 'O': 1.52, 'S': 1.80, 'P': 1.80}
def vdw(el):
    return VDW.get(el.upper(), 1.70)

HEAD = {'ASP': ['OD1', 'OD2'], 'GLU': ['OE1', 'OE2'], 'ASN': ['OD1', 'ND2'], 'GLN': ['OE1', 'NE2'],
        'HIS': ['CG', 'ND1', 'CD2', 'CE1', 'NE2'], 'THR': ['OG1', 'CG2'], 'SER': ['OG'], 'GLY': ['CA'],
        'LEU': ['CD1', 'CD2'], 'VAL': ['CG1', 'CG2'], 'TYR': ['CZ', 'OH'],
        'PHE': ['CG', 'CD1', 'CD2', 'CE1', 'CE2', 'CZ'], 'LYS': ['NZ'], 'ARG': ['CZ', 'NH1', 'NH2'],
        'ILE': ['CD1', 'CG2'], 'MET': ['SD', 'CE'], 'ALA': ['CB'], 'CYS': ['SG'],
        'TRP': ['CG', 'CD1', 'CD2', 'NE1', 'CE2'], 'PRO': ['CG', 'CD']}
TITR = {'ASP', 'GLU', 'HIS', 'LYS', 'ARG', 'TYR', 'CYS'}
WATERS = {'HOH', 'WAT', 'DOD'}

def positions(mode):
    # name -> residue number in this entry's author numbering
    if mode == 'ftn':
        three = {'H114': 114, 'E118': 118, 'Q119': 119, 'N127': 127, 'Y128': 128, 'Q130': 130, 'E131': 131}
        four = {'A154': 154, 'L158': 158, 'L162': 162, 'E166': 166, 'E167': 167}
        key3, key4, o3, o4 = 127, 162, 0, 0
    else:  # HuHF numbering: +4 at threefold, +7 at fourfold
        three = {'H114': 118, 'E118': 122, 'Q119': 123, 'N127': 131, 'Y128': 132, 'Q130': 134, 'E131': 135}
        four = {'A154': 161, 'L158': 165, 'L162': 169, 'E166': 173, 'E167': 174}
        key3, key4, o3, o4 = 131, 169, 4, 7
    return three, four, key3, key4, o3, o4

def build_model(path):
    st = gemmi.read_structure(path)
    st.setup_entities()
    model = st[0]
    npol = lambda m: sum(1 for c in m if len(c.get_polymer()) > 0)
    info = {'asu_polymer_chains': npol(model), 'n_assemblies': len(st.assemblies),
            'spacegroup': st.spacegroup_hm, 'resolution': st.resolution}
    use = None
    if len(st.assemblies) > 0:
        try:
            m2 = gemmi.make_assembly(st.assemblies[0], model, gemmi.HowToNameCopiedChain.Short)
            info['assembly1_polymer_chains'] = npol(m2)
            if npol(m2) == 24:
                use = m2
        except Exception as e:  # noqa
            info['assembly_error'] = repr(e)
            info['gemmi_assembly_names'] = [x for x in dir(gemmi) if 'assembl' in x.lower()]
    if use is None and npol(model) == 24:
        use = model
    return st, use, info

def groups_from_points(P):
    tree = cKDTree(P)
    d, idx = tree.query(P, k=3)
    parent = list(range(len(P)))
    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a
    for i in range(len(P)):
        for j in idx[i][1:3]:
            ra, rb = find(i), find(int(j))
            if ra != rb:
                parent[ra] = rb
    comps = {}
    for i in range(len(P)):
        comps.setdefault(find(i), []).append(i)
    return list(comps.values())

def first_conf_atoms(res, names=None):
    out = []
    for a in res:
        if a.altloc not in ('\0', 'A'):
            continue
        if names is None or a.name in names:
            out.append(a)
    return out

def pos(a):
    return np.array(a.pos.tolist())

def main(path, label, mode, outdir):
    three, four, key3, key4, o3, o4 = positions(mode)
    st, model, info = build_model(path)
    print(f'### {label} {path.split("/")[-1]} mode={mode} info={info}')
    if model is None:
        print('!! no 24-mer model could be built'); return
    chains = [c for c in model if len(c.get_polymer()) > 0]
    resmaps = [{r.seqid.num: r for r in c.get_polymer()} for c in chains]
    allca = []
    for rm in resmaps:
        for r in rm.values():
            a = r.find_atom('CA', '*')
            if a is not None:
                allca.append(pos(a))
    cen = np.mean(allca, axis=0)

    # all protein heavy atoms for profile
    A, R, meta = [], [], []
    for ci, c in enumerate(chains):
        for r in c.get_polymer():
            for a in r:
                if a.altloc not in ('\0', 'A') or a.element.name == 'H':
                    continue
                A.append(pos(a)); R.append(vdw(a.element.name)); meta.append((ci, r.name, r.seqid.num, a.name))
    A = np.array(A); R = np.array(R)

    result = {'label': label, 'info': info}
    axes_all = {}
    for kind, key, posd, zrange, size in (('3fold', key3, three, (36.0, 58.0), 3),
                                          ('4fold', key4, four, (36.75, 57.25), 4)):
        # key CA per chain
        idxs, P = [], []
        for ci, rm in enumerate(resmaps):
            if key in rm:
                a = rm[key].find_atom('CA', '*')
                if a is not None:
                    idxs.append(ci); P.append(pos(a))
        P = np.array(P)
        comps = groups_from_points(P)
        good = [g for g in comps if len(g) == size]
        print(f'-- {kind}: key residue {key}, chains with key CA {len(P)}, groups {len(comps)} (size {size}: {len(good)})')
        axes = []
        for g in good:
            cl = [idxs[i] for i in g]
            gcen = P[g].mean(axis=0)
            u = (gcen - cen); u /= np.linalg.norm(u)
            axes.append({'chains': cl, 'u': u})
        axes_all[kind] = axes
        # profile
        prof_min = []
        ring_rows = {k: {'z_head': [], 'rho_head': [], 'rho_min': [], 'rfree_contact': [], 'OO_nb': []} for k in posd}
        census10, census14 = [], []
        for ax in axes:
            u = ax['u']
            v = A - cen
            z = v @ u
            rho = np.sqrt(np.maximum((v * v).sum(1) - z * z, 0.0))
            m = (rho < 18) & (z > 22) & (z < 70)
            zz, rr, RR = z[m], rho[m], R[m]
            mi = np.where(m)[0]
            grid = np.arange(zrange[0] - 6, zrange[1] + 6, 0.25)
            prof = []
            for z0 in grid:
                sel = np.abs(zz - z0) < 8
                d = np.sqrt(rr[sel] ** 2 + (zz[sel] - z0) ** 2) - RR[sel]
                prof.append(d.min() if len(d) else 99.0)
            prof = np.array(prof)
            win = (grid >= zrange[0]) & (grid <= zrange[1])
            k = np.argmin(np.where(win, prof, 1e9))
            z0 = grid[k]
            sel = np.where(np.abs(zz - z0) < 8)[0]
            d = np.sqrt(rr[sel] ** 2 + (zz[sel] - z0) ** 2) - RR[sel]
            order = np.argsort(d)[:4]
            near = [meta[mi[sel[o]]][1:] + (round(float(d[o]), 2),) for o in order]
            # local minima list r<1.6
            loc = [(round(float(grid[i]), 2), round(float(prof[i]), 2)) for i in range(1, len(grid) - 1)
                   if win[i] and prof[i] < prof[i - 1] and prof[i] <= prof[i + 1] and prof[i] < 1.6]
            prof_min.append((float(prof[k]), float(z0), near, loc))
            # ring metrics
            cl = ax['chains']
            # order chains by angle
            e1 = np.cross(u, [1, 0, 0]);
            if np.linalg.norm(e1) < 1e-3:
                e1 = np.cross(u, [0, 1, 0])
            e1 /= np.linalg.norm(e1); e2 = np.cross(u, e1)
            for pname, num in posd.items():
                heads, rhomin, rfree, hz, hr = [], [], [], [], []
                resl = []
                for ci in cl:
                    rm = resmaps[ci]
                    if num not in rm:
                        continue
                    res = rm[num]
                    at = first_conf_atoms(res, HEAD.get(res.name, ['CA']))
                    if not at:
                        at = first_conf_atoms(res, ['CA'])
                    pp = np.array([pos(a) for a in at]) - cen
                    zc = pp @ u
                    rc = np.sqrt(np.maximum((pp * pp).sum(1) - zc * zc, 0))
                    hz.append(zc.mean()); hr.append(float(np.linalg.norm(pp.mean(0) - (pp.mean(0) @ u) * u)))
                    j = np.argmin(rc)
                    rhomin.append(float(rc[j])); rfree.append(float(rc[j] - vdw(at[j].element.name)))
                    cen_pp = pp.mean(0)
                    ang = np.arctan2(cen_pp @ e2, cen_pp @ e1)
                    heads.append((ang, [pos(a) for a in at]))
                if not hz:
                    continue
                ring_rows[pname]['z_head'].append(float(np.mean(hz)))
                ring_rows[pname]['rho_head'].append(float(np.mean(hr)))
                ring_rows[pname]['rho_min'].append(float(np.min(rhomin)))
                ring_rows[pname]['rfree_contact'].append(float(np.min(rfree)))
                heads.sort(key=lambda t: t[0])
                if len(heads) == size:
                    dmin = []
                    for i in range(size):
                        a1 = heads[i][1]; a2 = heads[(i + 1) % size][1]
                        dmin.append(min(np.linalg.norm(x - y) for x in a1 for y in a2))
                    ring_rows[pname]['OO_nb'].append(float(np.mean(dmin)))
            # census
            for Rc, store in ((10.0, census10), (14.0, census14)):
                cnt = {}
                for ci in range(len(chains)):
                    for num, res in resmaps[ci].items():
                        if res.name not in TITR:
                            continue
                        at = first_conf_atoms(res, HEAD.get(res.name))
                        if not at:
                            continue
                        pp = np.array([pos(a) for a in at]).mean(0) - cen
                        zc = pp @ u
                        rc = np.sqrt(max(pp @ pp - zc * zc, 0))
                        if rc < Rc and 33 < zc < 60:
                            cnt[res.name] = cnt.get(res.name, 0) + 1
                store.append(cnt)
        # summarise
        pm = np.array([p[0] for p in prof_min]); pz = np.array([p[1] for p in prof_min])
        print(f'   on-axis free-sphere min over {len(axes)} channels: r = {pm.min():.2f} / {np.median(pm):.2f} / {pm.max():.2f} A (min/median/max), z = {pz.min():.1f}-{pz.max():.1f}')
        print(f'   channel#0 nearest atoms at its minimum: {prof_min[0][2]}; local minima(z,r<1.6): {prof_min[0][3]}')
        for pname, d in ring_rows.items():
            if not d['z_head']:
                continue
            def f(x):
                x = np.array(x); return f'{x.min():.1f}/{np.median(x):.1f}/{x.max():.1f}' if len(x) else 'NA'
            resn = [resmaps[ax0['chains'][0]][posd[pname]].name if posd[pname] in resmaps[ax0['chains'][0]] else '?' for ax0 in axes[:1]]
            print(f'   {pname:5s}({resn[0]}) z_head {f(d["z_head"])}  rho_head {f(d["rho_head"])}  rho_min_headatom {f(d["rho_min"])}  r_free_contact {f(d["rfree_contact"])}  nbr-head-dist {f(d["OO_nb"])}')
        for Rc, store in ((10, census10), (14, census14)):
            keys = sorted({k for c in store for k in c})
            med = {k: float(np.median([c.get(k, 0) for c in store])) for k in keys}
            print(f'   titratable head-centroids within r<{Rc} A, 33<z<60 (median per channel): {med}')
        result[kind] = {'profile_min': [(p[0], p[1]) for p in prof_min],
                        'rings': ring_rows, 'census10': census10, 'census14': census14}

    # ions / heteroatoms near an axis
    print('-- heteroatoms (non-water) within 8 A of any axis (z 25-65):')
    het = []
    for ci, c in enumerate(model):
        for r in c:
            if r.het_flag != 'H' or r.name in WATERS:
                continue
            for a in r:
                p = pos(a) - cen
                best = None
                for kind, axes in axes_all.items():
                    for k, ax in enumerate(axes):
                        zc = p @ ax['u']; rc = np.sqrt(max(p @ p - zc * zc, 0))
                        if 25 < zc < 65 and rc < 8 and (best is None or rc < best[2]):
                            best = (kind, k, rc, zc)
                if best:
                    het.append((r.name, a.name, c.name, r.seqid.num, best[0], best[1], round(best[2], 2), round(best[3], 1), round(a.occ, 2), round(a.b_iso, 1)))
    from collections import Counter
    print('   n =', len(het), Counter((h[0], h[4]) for h in het))
    uniq = Counter((h[0], h[4], round(float(h[7]), 1), round(float(h[6]), 1), h[8], h[9]) for h in het)
    for k, v in sorted(uniq.items(), key=lambda t: (t[0][1], t[0][2])):
        print(f'    {k[0]:3s} axis={k[1]} z={k[2]} rho={k[3]} occ={k[4]} B={k[5]} copies={v}')

    # lead cross-check: min heavy-atom radial distance of selected residues to own axis
    print('-- min heavy-atom radial distance (A) to own axis for selected positions (median over chains) [FTN numbering; HuHF offset applied]')
    sel3 = [115, 116, 118, 119, 120, 127, 128, 130, 135, 139]
    sel4 = [154, 158, 162, 166, 167]
    own = {}
    for kind, axes in axes_all.items():
        for ax in axes:
            for ci in ax['chains']:
                own.setdefault(ci, {})[kind] = ax['u']
    for kind, sel, off in (('3fold', sel3, o3), ('4fold', sel4, o4)):
        row = {}
        for s in sel:
            vals = []
            for ci, rm in enumerate(resmaps):
                if kind not in own.get(ci, {}):
                    continue
                num = s + off
                if num not in rm:
                    continue
                u = own[ci][kind]
                best = 1e9
                for a in rm[num]:
                    if a.altloc not in ('\0', 'A'):
                        continue
                    p = pos(a) - cen
                    zc = p @ u; rc = np.sqrt(max(p @ p - zc * zc, 0))
                    best = min(best, rc)
                vals.append(best)
            if vals:
                row[f'{s}{rm[s + off].name if (s + off) in rm else ""}'] = round(float(np.median(vals)), 1)
        print(f'   {kind}: {row}')
    # fourfold: coupling of residue 167 (FTN: Glu in FTN-1, His in FTN-2) to the 166 ring
    r166, r167 = four['E166'], four['E167']
    dd = []
    for ax in axes_all.get('4fold', []):
        h166 = []
        for ci in ax['chains']:
            if r166 in resmaps[ci]:
                h166 += [pos(a) for a in first_conf_atoms(resmaps[ci][r166], HEAD.get(resmaps[ci][r166].name, ['CA']))]
        for ci in ax['chains']:
            if r167 in resmaps[ci] and h166:
                h167 = [pos(a) for a in first_conf_atoms(resmaps[ci][r167], HEAD.get(resmaps[ci][r167].name, ['CA']))]
                if h167:
                    dd.append(min(np.linalg.norm(x - y) for x in h167 for y in h166))
    if dd:
        print(f'-- 4fold: residue {r167} head atoms to nearest {r166}-ring head atom (any chain in the same channel): min/median/max = {min(dd):.1f}/{np.median(dd):.1f}/{max(dd):.1f} A (n={len(dd)}); resname {resmaps[0][r167].name if r167 in resmaps[0] else "?"}')
    import os
    os.makedirs(outdir, exist_ok=True)
    with open(f'{outdir}/rings_{label}.json', 'w') as fh:
        json.dump(result, fh, default=float)

if __name__ == '__main__':
    main(*sys.argv[1:5])
