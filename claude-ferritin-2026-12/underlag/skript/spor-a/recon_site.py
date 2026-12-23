"""Asn106-miljo og ferroksidasesenter (FC) per kjede, med krystallsymmetri (kun lesing).

Bruk: python3 -I recon_site.py <cif.gz> <HuHF-offset: 0 for FTN, 4 for HuHF> <METALL: FE|MG> [detalj-kjede]
Alle posisjoner er i Angstrom. Rest-nummer er auth_seq_id. FTN-nummer = oppforingens nummer - offset.
"""
import sys
import statistics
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


def main() -> None:
    path, off, metal = sys.argv[1], int(sys.argv[2]), sys.argv[3].upper()
    detail_chain = sys.argv[4] if len(sys.argv) > 4 else None
    st = gemmi.read_structure(path)
    st.setup_entities()
    model = st[0]
    cell = st.cell
    if cell.a < 5 or cell.volume < 1000:  # degenerert celle i kryo-EM-fil
        xs = [a.pos for ch in model for r in ch for a in r]
        mx = max(max(p.x for p in xs), max(p.y for p in xs), max(p.z for p in xs))
        cell = gemmi.UnitCell(2 * mx + 400, 2 * mx + 400, 2 * mx + 400, 90, 90, 90)
        for ch in model:
            for r in ch:
                for a in r:
                    a.pos = gemmi.Position(a.pos.x + mx + 200, a.pos.y + mx + 200, a.pos.z + mx + 200)
    ns = gemmi.NeighborSearch(model, cell, 6.0).populate()
    n106, nFC = 106 + off, {k: v + off for k, v in
                           {'E23': 23, 'Y30': 30, 'E57': 57, 'E58': 58, 'H61': 61, 'E103': 103, 'Q137': 137}.items()}

    def near(pos, rad, skip=None):
        out = []
        for mk in ns.find_atoms(pos, '\0', radius=rad):
            cra = mk.to_cra(model)
            d = ns.dist(pos, mk.pos)
            if skip is not None and skip(cra):
                continue
            out.append((d, cra, mk))
        return sorted(out, key=lambda t: t[0])

    def lab(cra, mk=None):
        a = cra.atom
        alt = a.altloc if a.altloc != '\0' else ''
        sym = f"~{mk.image_idx}" if (mk is not None and mk.image_idx != 0) else ''
        return f"{cra.chain.name}{sym}:{cra.residue.name}{cra.residue.seqid.num}:{a.name}{alt}"

    rows = []
    for ch in model:
        for r in ch:
            if r.name.upper() == metal:
                for a in r:
                    rows.append((ch, r, a))
    print(f"== {st.name} | {len(rows)} {metal}-atomer i ASU | celle {cell.a:.1f} {cell.b:.1f} {cell.c:.1f}")

    stats = collections = None
    agg = {'FeND2': [], 'FeOD1': [], 'FeOE': []}
    for ch, r, a in rows:
        # finn Asn106(+off) naermest metallet (alle symmetri-bilder)
        cand = near(a.pos, 5.0, skip=lambda c: not (c.residue.seqid.num == n106 and c.atom.name in ('OD1', 'ND2', 'CG', 'CB', 'CA', 'OG1', 'CG1', 'CG2')))
        if not cand:
            continue
        # fra naermeste Asn106-atom, ta kjeden
        ch106 = cand[0][1].chain.name
        res106 = cand[0][1].residue
        d = {c.atom.name: (dist, c) for dist, c, mk in cand if c.chain.name == ch106}
        # ligander <= 2.9 A
        lig = [(dist, c) for dist, c, mk in near(a.pos, 2.9) if not (c.residue.seqid.num == r.seqid.num and c.atom.name == a.name and c.chain.name == ch.name)]
        ligs = '; '.join(f"{lab(c)} {dist:.2f}" for dist, c in lig)
        if res106.name == 'ASN':
            dN = d.get('ND2', (float('nan'),))[0]
            dO = d.get('OD1', (float('nan'),))[0]
            agg['FeND2'].append(dN)
            agg['FeOD1'].append(dO)
        resn106 = res106.name
        print(f"-- {metal} {ch.name}{r.seqid.num} occ={a.occ:.2f} B={a.b_iso:.1f} | naermest pos{n106}: kjede {ch106} {resn106} | "
              + (f"Fe..OD1 {d['OD1'][0]:.2f}  Fe..ND2 {d['ND2'][0]:.2f} " if 'ND2' in d else
                 f"Fe..CG1 {d.get('CG1', (np.nan,))[0]:.2f} Fe..CG2 {d.get('CG2', (np.nan,))[0]:.2f}"))
        print(f"   ligander <=2.9: {ligs}")

    # sammendrag
    def ms(v):
        v = [x for x in v if x == x]
        if len(v) < 2:
            return str(v)
        return f"n={len(v)} snitt {statistics.mean(v):.2f} sd {statistics.stdev(v):.2f} min {min(v):.2f} maks {max(v):.2f}"
    if agg['FeND2']:
        print(f"SAMMENDRAG Fe..ND2: {ms(agg['FeND2'])}")
        print(f"SAMMENDRAG Fe..OD1: {ms(agg['FeOD1'])}")

    # detaljert miljo for en valgt kjede
    if detail_chain:
        ch = model[detail_chain]
        res = [r for r in ch if r.seqid.num == n106][0]
        print(f"=== DETALJ kjede {detail_chain} rest {res.name}{n106} (altloc/occ/B)")
        for a in res:
            print(f"   {a.name:4s} altloc={a.altloc if a.altloc != chr(0) else '-'} occ={a.occ:.2f} B={a.b_iso:.1f} xyz=({a.pos.x:.2f},{a.pos.y:.2f},{a.pos.z:.2f})")
        for an in ('OD1', 'ND2', 'OG1', 'CG1', 'CG2'):
            if res.find_atom(an, '*') is None:
                continue
            a = res.find_atom(an, '*')
            nb = near(a.pos, 3.7, skip=lambda c: c.residue.seqid.num == n106 and c.chain.name == detail_chain)
            print(f"   naboer til {an} (<=3.7 A):")
            for dist, c, mk in nb:
                t = hb_type(c.residue.name, c.atom.name)
                print(f"      {lab(c):26s} {dist:.2f}  type={t or '-'} B={c.atom.b_iso:.1f} occ={c.atom.occ:.2f}")
        # flip-skår
        o = res.find_atom('OD1', '*') if res.name == 'ASN' else None
        n = res.find_atom('ND2', '*') if res.name == 'ASN' else None
        if o and n:
            def score(pos, role):
                s, det = 0, []
                for dist, c, mk in near(pos, 3.4, skip=lambda c: c.residue.seqid.num == n106 and c.chain.name == detail_chain):
                    t = hb_type(c.residue.name, c.atom.name)
                    el = c.atom.element.name
                    if el in ('Fe', 'Mg'):
                        v = 1 if role == 'A' else -1
                    elif t == '':
                        v = 0
                    elif role == 'A':   # akseptor ved posisjonen: gunstig med donor/B, ugunstig med ren akseptor
                        v = 1 if t in ('D', 'B') else -1
                    else:               # donor ved posisjonen
                        v = 1 if t in ('A', 'B') else -1
                    s += v
                    det.append(f"{lab(c)}({dist:.2f},{t or '-'},{v:+d})")
                return s, det
            sO, dO = score(o.pos, 'A')
            sN, dN = score(n.pos, 'D')
            sOf, dOf = score(n.pos, 'A')
            sNf, dNf = score(o.pos, 'D')
            print(f"   FLIP: naavaerende O@OD1-pos {sO:+d} + N@ND2-pos {sN:+d} = {sO + sN:+d} | snudd: O@ND2-pos {sOf:+d} + N@OD1-pos {sNf:+d} = {sOf + sNf:+d}")
            print(f"      OD1-pos naboer: {'; '.join(dO)}")
            print(f"      ND2-pos naboer: {'; '.join(dN)}")
        # naboer til resten 104,105,107,108 sidekjeder mot Asn106 og FC-ligander
        print("   kontakter mellom sidekjeder 104/105/107/108 og Asn106/FC (<=4.2 A, tungatomer, uten egen rest):")
        for num in (104 + off, 105 + off, 107 + off, 108 + off):
            rr = [x for x in ch if x.seqid.num == num][0]
            seen = {}
            for a in rr:
                if a.name in ('N', 'C', 'O', 'CA'):
                    continue
                for dist, c, mk in near(a.pos, 4.2, skip=lambda c: c.residue.seqid.num == num and c.chain.name == detail_chain):
                    if c.residue.seqid.num == n106 and c.chain.name == detail_chain or (c.chain.name == detail_chain and c.residue.seqid.num in nFC.values()) or c.atom.element.name in ('Fe', 'Mg'):
                        key = (a.name, lab(c))
                        if key not in seen or seen[key] > dist:
                            seen[key] = dist
            top = sorted(seen.items(), key=lambda kv: kv[1])[:6]
            print(f"      {rr.name}{num}: " + '; '.join(f"{k[0]}-{k[1]} {v:.2f}" for k, v in top))
        # saltbroer/H-bindinger for Lys104/Arg104 og Glu108
        for num in (104 + off, 108 + off):
            rr = [x for x in ch if x.seqid.num == num][0]
            for a in rr:
                if a.name in ('NZ', 'NH1', 'NH2', 'NE', 'OE1', 'OE2', 'CD', 'CB'):
                    pass
            fa = [a for a in rr if hb_type(rr.name, a.name) and a.name not in ('N', 'O')]
            for a in fa:
                nb = near(a.pos, 3.5, skip=lambda c: c.residue.seqid.num == num and c.chain.name == detail_chain)
                nb = [(dist, c) for dist, c, mk in nb if hb_type(c.residue.name, c.atom.name) or c.atom.element.name in ('Fe', 'Mg')]
                print(f"      polare naboer {rr.name}{num}:{a.name}: " + '; '.join(f"{lab(c)} {dist:.2f}" for dist, c in nb[:6]))


if __name__ == "__main__":
    main()
