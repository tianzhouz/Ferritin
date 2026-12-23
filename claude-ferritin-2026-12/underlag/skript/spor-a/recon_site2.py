"""Asn106-miljo og ferroksidasesenter (FC) per kjede, med krystallsymmetri og altlocs (kun lesing).

Bruk: python3 -I recon_site2.py <cif.gz> <offset: 0 for FTN, 4 for HuHF> <METALL: FE|MG> [detalj-kjede]
Rest-nummer er auth_seq_id; FTN-nummer = oppforingens nummer - offset. Avstander i Angstrom.
"""
import sys
import statistics
import math
import numpy as np
import gemmi

TYP = {('ASP', 'OD1'): 'A', ('ASP', 'OD2'): 'A', ('GLU', 'OE1'): 'A', ('GLU', 'OE2'): 'A',
       ('ASN', 'OD1'): 'A', ('ASN', 'ND2'): 'D', ('GLN', 'OE1'): 'A', ('GLN', 'NE2'): 'D',
       ('SER', 'OG'): 'B', ('THR', 'OG1'): 'B', ('TYR', 'OH'): 'B', ('LYS', 'NZ'): 'D',
       ('ARG', 'NE'): 'D', ('ARG', 'NH1'): 'D', ('ARG', 'NH2'): 'D', ('HIS', 'ND1'): 'B',
       ('HIS', 'NE2'): 'B', ('TRP', 'NE1'): 'D', ('MET', 'SD'): 'A', ('CYS', 'SG'): 'B'}


def hb_type(resn, an):
    if resn in ('HOH', 'DOD'):
        return 'B'
    if an == 'N' and resn != 'PRO':
        return 'D'
    if an in ('O', 'OXT'):
        return 'A'
    return TYP.get((resn, an), '')


def alt_of(a):
    return a.altloc if a.altloc != '\0' else ''


def main() -> None:
    path, off, metal = sys.argv[1], int(sys.argv[2]), sys.argv[3].upper()
    detail_chain = sys.argv[4] if len(sys.argv) > 4 else None
    st = gemmi.read_structure(path)
    st.setup_entities()
    model = st[0]
    cell = st.cell
    if cell.a < 5 or cell.volume < 1000:   # kryo-EM: degenerert celle -> stor P1-boks
        xs = [a.pos for ch in model for r in ch for a in r]
        mx = max(max(abs(p.x) for p in xs), max(abs(p.y) for p in xs), max(abs(p.z) for p in xs))
        cell = gemmi.UnitCell(2 * mx + 400, 2 * mx + 400, 2 * mx + 400, 90, 90, 90)
        for ch in model:
            for r in ch:
                for a in r:
                    a.pos = gemmi.Position(a.pos.x + mx + 200, a.pos.y + mx + 200, a.pos.z + mx + 200)
    ns = gemmi.NeighborSearch(model, cell, 6.0).populate()
    n106 = 106 + off

    def near(pos, rad):
        out = []
        for mk in ns.find_atoms(pos, '\0', radius=rad):
            out.append((ns.dist(pos, mk.pos), mk.to_cra(model), mk))
        return sorted(out, key=lambda t: t[0])

    def lab(cra, mk=None):
        sym = f"~{mk.image_idx}" if (mk is not None and mk.image_idx != 0) else ''
        return f"{cra.chain.name}{sym}:{cra.residue.name}{cra.residue.seqid.num}:{cra.atom.name}{alt_of(cra.atom)}"

    def chi(res, alt=''):
        def P(n):
            for a in res:
                if a.name == n and alt_of(a) in (alt, ''):
                    return a.pos
            return None
        pts = [P(n) for n in ('N', 'CA', 'CB', 'CG')]
        p5 = P('OD1') if P('OD1') is not None else P('CG1')
        c1 = math.degrees(gemmi.calculate_dihedral(*pts)) if all(p is not None for p in pts) else float('nan')
        q = [P('CA'), P('CB'), P('CG'), p5]
        c2 = math.degrees(gemmi.calculate_dihedral(*q)) if all(p is not None for p in q) else float('nan')
        return c1, c2

    rows = [(ch, r, a) for ch in model for r in ch if r.name.upper() == metal for a in r]
    print(f"== {st.name} | {len(rows)} {metal}-atomer i ASU | celle {cell.a:.1f} {cell.b:.1f} {cell.c:.1f}")
    agg = {'N': [], 'O': []}
    flipdat = []
    for ch, r, a in rows:
        cand = [(d, c, mk) for d, c, mk in near(a.pos, 5.0)
                if c.residue.seqid.num == n106 and c.atom.name in ('OD1', 'ND2', 'CG', 'CG1', 'CG2', 'CB')]
        if not cand:
            continue
        ch106 = cand[0][1].chain.name
        res106 = [x for x in model[ch106] if x.seqid.num == n106][0]
        d = {}
        for dist, c, mk in cand:
            if c.chain.name == ch106:
                d[(c.atom.name, alt_of(c.atom))] = min(dist, d.get((c.atom.name, alt_of(c.atom)), 99.0))
        lig = [(dist, c, mk) for dist, c, mk in near(a.pos, 2.9)
               if not (c.residue.seqid.num == r.seqid.num and c.atom.name == a.name and c.chain.name == ch.name)]
        ligs = '; '.join(f"{lab(c, mk)}{'' if c.atom.occ == 1 else '(occ %.2f)' % c.atom.occ} {dist:.2f}" for dist, c, mk in lig)
        pairs = '  '.join(f"{an}{('[' + al + ']') if al else ''} {v:.2f}" for (an, al), v in sorted(d.items()) if an in ('OD1', 'ND2', 'CG1', 'CG2'))
        alts = sorted({alt_of(x) for x in res106})
        c1 = chi(res106, alts[-1] if alts[-1] else '')
        print(f"-- {metal} {ch.name}{r.seqid.num} occ={a.occ:.2f} B={a.b_iso:.1f} | {res106.name}{n106}({ch106}) altlocs={alts} chi1={c1[0]:.0f} chi2={c1[1]:.0f} | {pairs}")
        print(f"   ligander <=2.9: {ligs}")
        for (an, al), v in d.items():
            if an == 'ND2':
                agg['N'].append(v)
            if an == 'OD1':
                agg['O'].append(v)

        if res106.name == 'ASN' and alts == ['']:
            o, n = res106.find_atom('OD1', '*'), res106.find_atom('ND2', '*')

            def score(pos, role):
                s, det = 0, []
                for dist, c, mk in near(pos, 3.4):
                    if c.residue.seqid.num == n106 and c.chain.name == ch106:
                        continue
                    el = c.atom.element.name
                    if el in ('Fe', 'Mg'):
                        v, t = (1 if role == 'A' else -1), 'M'
                    elif ns.dist(a.pos, mk.pos) < 2.7:
                        v, t = 0, 'L'
                    else:
                        t = hb_type(c.residue.name, c.atom.name)
                        if t == '':
                            v = 0
                        elif role == 'A':
                            v = 1 if t in ('D', 'B') else -1
                        else:
                            v = 1 if t in ('A', 'B') else -1
                    s += v
                    det.append(f"{lab(c, mk)}({dist:.2f},{t or '-'},{v:+d})")
                return s, det
            sO, dO = score(o.pos, 'A')
            sN, dN = score(n.pos, 'D')
            sOf, _ = score(n.pos, 'A')
            sNf, _ = score(o.pos, 'D')
            flipdat.append((ch106, sO + sN, sOf + sNf))
            if detail_chain == ch106:
                print(f"   FLIP {ch106}: naavaerende {sO + sN:+d} (O@OD1 {sO:+d}, N@ND2 {sN:+d}) | snudd {sOf + sNf:+d} (O@ND2 {sOf:+d}, N@OD1 {sNf:+d})")
                print(f"      OD1-pos: {'; '.join(dO)}")
                print(f"      ND2-pos: {'; '.join(dN)}")
            P = lambda nm: np.array(res106.find_atom(nm, '*').pos.tolist())
            cb, cg, od, nd, fe = P('CB'), P('CG'), P('OD1'), P('ND2'), np.array(a.pos.tolist())
            nrm = np.cross(od - cg, nd - cg)
            nrm /= np.linalg.norm(nrm)
            ang = lambda x, y, z: math.degrees(math.acos(np.dot(x - y, z - y) / np.linalg.norm(x - y) / np.linalg.norm(z - y)))
            if detail_chain == ch106:
                print(f"   amid {ch106}: Fe utenfor planet {abs(np.dot(fe - cg, nrm)):.2f} A; vinkel CG-ND2..Fe {ang(cg, nd, fe):.0f}; CG-OD1..Fe {ang(cg, od, fe):.0f}; B(OD1)={res106.find_atom('OD1', '*').b_iso:.1f} B(ND2)={res106.find_atom('ND2', '*').b_iso:.1f} B(CG)={res106.find_atom('CG', '*').b_iso:.1f}")

    def ms(v):
        v = [x for x in v if x == x]
        return f"n={len(v)} snitt {statistics.mean(v):.2f} sd {statistics.stdev(v) if len(v) > 1 else 0:.2f} min {min(v):.2f} maks {max(v):.2f}" if v else 'ingen'
    print(f"SAMMENDRAG Fe..ND2: {ms(agg['N'])}")
    print(f"SAMMENDRAG Fe..OD1: {ms(agg['O'])}")
    if flipdat:
        better = sum(1 for _, c, f in flipdat if f > c)
        same = sum(1 for _, c, f in flipdat if f == c)
        print(f"SAMMENDRAG flip-skaar: n={len(flipdat)}; snudd bedre i {better}, lik i {same}; naavaerende gj.snitt {statistics.mean(c for _, c, _ in flipdat):+.1f}, snudd {statistics.mean(f for _, _, f in flipdat):+.1f}")

    diffs = []
    for ch in model:
        for rr in ch:
            if rr.name == 'ASN' and rr.seqid.num != n106 and not any(alt_of(x) for x in rr):
                o, n = rr.find_atom('OD1', '*'), rr.find_atom('ND2', '*')
                if o and n:
                    diffs.append(o.b_iso - n.b_iso)
    if diffs:
        print(f"KONTROLL alle andre Asn: n={len(diffs)} B(OD1)-B(ND2) snitt {statistics.mean(diffs):+.2f} sd {statistics.stdev(diffs):.2f}; andel OD1>ND2 {sum(1 for x in diffs if x > 0) / len(diffs):.2f}")

    if detail_chain:
        ch = model[detail_chain]
        res = [r for r in ch if r.seqid.num == n106][0]
        print(f"=== DETALJ kjede {detail_chain} rest {res.name}{n106} (altloc/occ/B)")
        for a in res:
            if a.name in ('CB', 'CG', 'OD1', 'ND2', 'CG1', 'CG2'):
                print(f"   {a.name:4s} alt={alt_of(a) or '-'} occ={a.occ:.2f} B={a.b_iso:.1f}")
        for an in ('OD1', 'ND2', 'CG1', 'CG2'):
            for a in [x for x in res if x.name == an]:
                nb = [(dd, c, mk) for dd, c, mk in near(a.pos, 3.7) if not (c.residue.seqid.num == n106 and c.chain.name == detail_chain)]
                print(f"   naboer til {an}[{alt_of(a) or '-'}] (<=3.7 A):")
                for dist, c, mk in nb[:9]:
                    print(f"      {lab(c, mk):28s} {dist:.2f} type={hb_type(c.residue.name, c.atom.name) or '-'} B={c.atom.b_iso:.1f} occ={c.atom.occ:.2f}")
        print("   sidekjede-kontakter (<=4.5 A; naboer i sekvensen +-1 utelatt) for 104/105/108/60:")
        for num in (104 + off, 105 + off, 108 + off, 60 + off):
            rr = [x for x in ch if x.seqid.num == num]
            if not rr:
                continue
            rr = rr[0]
            seen = {}
            for a in rr:
                if a.name in ('N', 'C', 'O', 'CA') and rr.name != 'GLY':
                    continue
                for dist, c, mk in near(a.pos, 4.5):
                    if c.chain.name == detail_chain and abs(c.residue.seqid.num - num) <= 1 and mk.image_idx == 0:
                        continue
                    if c.residue.name in ('HOH',):
                        continue
                    key = f"{c.chain.name}{('~%d' % mk.image_idx) if mk.image_idx else ''}:{c.residue.name}{c.residue.seqid.num}"
                    seen[key] = min(seen.get(key, 99), dist)
            top = sorted(seen.items(), key=lambda kv: kv[1])[:12]
            print(f"      {rr.name}{num}: " + ', '.join(f"{k} {v:.1f}" for k, v in top))
        for num in (104 + off, 108 + off, 60 + off):
            rr = [x for x in ch if x.seqid.num == num]
            if not rr:
                continue
            rr = rr[0]
            for a in rr:
                if hb_type(rr.name, a.name) and a.name not in ('N', 'O'):
                    nb = [(dist, c, mk) for dist, c, mk in near(a.pos, 3.5) if not (c.residue.seqid.num == num and c.chain.name == detail_chain)
                          and (hb_type(c.residue.name, c.atom.name) or c.atom.element.name in ('Fe', 'Mg'))]
                    print(f"      polare naboer {rr.name}{num}:{a.name}: " + '; '.join(f"{lab(c, mk)} {dist:.2f}" for dist, c, mk in nb[:6]))


if __name__ == "__main__":
    main()
