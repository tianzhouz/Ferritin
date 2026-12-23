"""Kort oppsummering av en PDB/mmCIF-oppføring (kun lesing).

Bruk:  python -I inspect_entry.py <sti til .cif.gz> [rest1 rest2 ...]
Første argument er filsti; resterende argumenter er forfatternummer (auth_seq_id) som skal skrives ut.
"""
import sys
import gemmi


def main() -> None:
    path = sys.argv[1]
    wanted = [int(x) for x in sys.argv[2:]]
    st = gemmi.read_structure(path)
    st.setup_entities()
    print(f"== {st.name}  | {st.spacegroup_hm}  | oppløsning {st.resolution:.2f} Å  | modeller: {len(st)}")
    print(f"   cella: {st.cell.a:.1f} {st.cell.b:.1f} {st.cell.c:.1f}  | NCS-operasjoner: {len(st.ncs)}")
    print(f"   assemblies: {[(a.name, len(a.generators)) for a in st.assemblies]}")
    m = st[0]
    print(f"   kjeder i asymmetrisk enhet: {[ (c.name, len(c)) for c in m ]}")
    for e in st.entities:
        if e.entity_type == gemmi.EntityType.Polymer:
            seq = gemmi.one_letter_code(e.full_sequence)
            print(f"   entitet {e.name}: polymer, kjeder {e.subchains}, lengde {len(seq)}")
            print(f"      {seq}")
        else:
            print(f"   entitet {e.name}: {e.entity_type.name}, subchains {e.subchains}")
    # metaller/ligander i første kjede-gruppe
    seen = {}
    for ch in m:
        for res in ch:
            if res.het_flag == 'H' and res.name not in ('HOH', 'DOD'):
                seen.setdefault(res.name, []).append((ch.name, res.seqid.num))
    print("   hetero (ikke vann):", {k: len(v) for k, v in seen.items()})
    first = m[0]
    if wanted:
        print(f"   utvalgte rester i kjede {first.name} (auth_seq_id):")
        for res in first:
            if res.seqid.num in wanted and res.het_flag == 'A':
                print(f"      {res.name}{res.seqid.num}")


if __name__ == "__main__":
    main()
