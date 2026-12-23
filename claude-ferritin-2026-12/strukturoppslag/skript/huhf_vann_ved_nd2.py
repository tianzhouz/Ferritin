#!/usr/bin/env python3
"""Sjekker vann og metall ved ND2-posisjonen til FTN-2 Asn106 i HuHF-oppføringer etter superponering.

Bruk: python -I huhf_vann_ved_nd2.py <7urh.cif.gz> <huhf1.cif.gz> [<huhf2.cif.gz> ...]
Superponerer Calpha (FTN-nummer n -> HuHF-nummer n+4, n <= 135, innen 14 A fra Fe i 7URH kjede A)
og skriver avstander fra 7URH ND2/OD1/Fe til metaller, Val110 og de naermeste vannmolekylene (HOH O) i HuHF-modellen.
Kun lesing. Ingen symmetrigenerering (asymmetrisk enhet), kjede A.
"""
import sys
import numpy as np
import gemmi


def load(path):
    st = gemmi.read_structure(path)
    st.setup_entities()
    st.remove_hydrogens()
    return st


def main():
    ref = load(sys.argv[1])
    rch = ref[0]["A"]
    # Fe naer FC i kjede A: ta Fe-atomet i kjede A (7URH har Fe som egne residuer)
    fes = []
    for c in ref[0]:
        for r in c:
            if r.name == "FE":
                for a in r:
                    fes.append(a)
    # velg Fe naermest Glu23 OE1 i kjede A
    glu23 = [r for r in rch if r.seqid.num == 23 and r.het_flag == "A"][0]
    oe1 = glu23["OE1"][0].pos
    fe = min(fes, key=lambda a: a.pos.dist(oe1))
    fepos = np.array(fe.pos.tolist())
    asn = [r for r in rch if r.seqid.num == 106 and r.het_flag == "A"][0]
    nd2 = np.array(asn["ND2"][0].pos.tolist())
    od1 = np.array(asn["OD1"][0].pos.tolist())
    # Calpha-sett innen 14 A fra Fe, n <= 135
    ref_ca = {}
    for r in rch:
        if r.het_flag != "A" or r.seqid.num > 135:
            continue
        ca = r.find_atom("CA", "*")
        if ca is None:
            continue
        if np.linalg.norm(np.array(ca.pos.tolist()) - fepos) <= 14.0:
            ref_ca[r.seqid.num] = ca.pos
    print(f"7URH: Fe-okk {fe.occ:.2f}, Calpha-ankere {len(ref_ca)}; ND2 -> Fe {np.linalg.norm(nd2-fepos):.2f} A")
    for path in sys.argv[2:]:
        st = load(path)
        ch = st[0]["A"]
        mov = {}
        for r in ch:
            if r.het_flag != "A":
                continue
            n = r.seqid.num - 4
            if n in ref_ca:
                ca = r.find_atom("CA", "*")
                if ca is not None:
                    mov[n] = ca.pos
        keys = sorted(set(ref_ca) & set(mov))
        sup = gemmi.superpose_positions([ref_ca[k] for k in keys], [mov[k] for k in keys])
        T = sup.transform
        print(f"\n== {st.name}  (chain A)  ankere {len(keys)}  RMSD {sup.rmsd:.2f} A")
        # Val110 / rest ved 106+4
        r110 = [r for r in ch if r.seqid.num == 110 and r.het_flag == "A"]
        if r110:
            r = r110[0]
            print(f"  rest 110 i HuHF: {r.name}")
            for a in r:
                if a.name in ("CG1", "CG2", "CG", "OD1", "ND2", "CB"):
                    p = np.array(T.apply(a.pos).tolist())
                    print(f"    {a.name:4s} -> ND2(7URH) {np.linalg.norm(p-nd2):.2f}  OD1(7URH) {np.linalg.norm(p-od1):.2f}  Fe(7URH) {np.linalg.norm(p-fepos):.2f}")
        # metaller og vann i ASU naer FC
        rows = []
        for c in st[0]:
            for r in c:
                if r.het_flag == "A":
                    continue
                for a in r:
                    p = np.array(T.apply(a.pos).tolist())
                    dnd = float(np.linalg.norm(p - nd2))
                    dfe = float(np.linalg.norm(p - fepos))
                    if min(dnd, dfe) <= 6.0:
                        rows.append((r.name, a.name, c.name, r.seqid.num, a.occ, a.b_iso, dnd, float(np.linalg.norm(p-od1)), dfe))
        rows.sort(key=lambda x: x[8])
        print("  hetero-atomer innen 6 A av 7URH ND2 eller Fe (kjede, rest, atom, okk, B, d(ND2), d(OD1), d(Fe)):")
        for r in rows:
            print(f"    {r[0]:4s} {r[1]:4s} {r[2]}{r[3]:<5d} occ {r[4]:.2f} B {r[5]:5.1f}   {r[6]:.2f}  {r[7]:.2f}  {r[8]:.2f}")


if __name__ == "__main__":
    main()
