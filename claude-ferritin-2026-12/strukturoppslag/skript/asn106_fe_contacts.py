#!/usr/bin/env python3
"""Fe-kontakter til ferroksidasesenteret og Asn106 i kjede A (kun lesing).

Skriver for hver Fe i den asymmetriske enheten som ligger innen 3,0 Å av Glu23, Glu58 eller His61 i kjede A:
  - alle ligandatomer innen 3,0 Å (alle alternative posisjoner)
  - alle Asn106-sidekjedeatomer (ND2, OD1) med avstand til Fe, okkupans og B-faktor, per alternativ posisjon
  - Fe-okkupans og B-faktor
Bruk: python -I asn106_fe_contacts.py <cif.gz> [kjede=A]
"""
import sys
import numpy as np
import gemmi


def main():
    path = sys.argv[1]
    cid = sys.argv[2] if len(sys.argv) > 2 else "A"
    st = gemmi.read_structure(path)
    st.setup_entities()
    model = st[0]
    ch = model[cid]
    lig_nums = {23: "Glu23", 58: "Glu58", 61: "His61"}
    fes = []
    for c in model:
        for r in c:
            if r.name == "FE":
                for a in r:
                    fes.append((c.name, r.seqid.num, a))
    print(f"== {st.name}  Fe i asymmetrisk enhet: {len(fes)}")
    ligand_atoms = []
    for r in ch:
        if r.het_flag == "A" and r.seqid.num in lig_nums:
            for a in r:
                if a.element.name in ("O", "N") and a.name not in ("N", "O"):
                    ligand_atoms.append((f"{r.name}{r.seqid.num}:{a.name}", a))
    asn = [r for r in ch if r.het_flag == "A" and r.seqid.num == 106]
    for fch, fnum, fa in fes:
        fpos = np.array(fa.pos.tolist())
        near = []
        for lab, a in ligand_atoms:
            d = float(np.linalg.norm(fpos - np.array(a.pos.tolist())))
            if d <= 3.0:
                alt = a.altloc if a.altloc != "\0" else "-"
                near.append((d, lab, alt))
        if not near:
            continue
        near.sort()
        print(f"  Fe {fch}{fnum} (occ {fa.occ:.2f}, B {fa.b_iso:.1f}):")
        for d, lab, alt in near:
            print(f"     {lab:12s} alt {alt}  {d:.2f} Å")
        for r in asn:
            for a in r:
                if a.name in ("ND2", "OD1", "CG"):
                    d = float(np.linalg.norm(fpos - np.array(a.pos.tolist())))
                    alt = a.altloc if a.altloc != "\0" else "-"
                    print(f"     {r.name}{r.seqid.num}:{a.name:3s} alt {alt}  {d:.2f} Å  occ {a.occ:.2f}  B {a.b_iso:.1f}")


if __name__ == "__main__":
    main()
