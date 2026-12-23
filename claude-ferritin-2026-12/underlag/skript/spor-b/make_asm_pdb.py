#!/usr/bin/env python
"""Write protein-only assembly-1 PDB files (24-mers) for PROPKA (delanalyse B).
Usage: python -I make_asm_pdb.py <outdir> <ID:path> [<ID:path> ...]
"""
import sys, os
import gemmi

outdir = sys.argv[1]
os.makedirs(outdir, exist_ok=True)
for arg in sys.argv[2:]:
    pid, path = arg.split(':', 1)
    st = gemmi.read_structure(path)
    st.setup_entities()
    m = gemmi.make_assembly(st.assemblies[0], st[0], gemmi.HowToNameCopiedChain.Short)
    m.remove_ligands_and_waters()
    st2 = gemmi.Structure()
    st2.add_model(m)
    st2.remove_alternative_conformations()
    st2.cell = gemmi.UnitCell(1, 1, 1, 90, 90, 90)
    out = os.path.join(outdir, f'{pid}_asm.pdb')
    st2.write_pdb(out)
    nch = sum(1 for c in st2[0])
    nat = sum(1 for c in st2[0] for r in c for a in r)
    print(pid, 'chains', nch, 'atoms', nat, '->', out)
