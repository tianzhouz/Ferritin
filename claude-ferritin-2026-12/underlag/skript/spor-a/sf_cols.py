"""Les kolonner i en SF-mmCIF (kun lesing). Bruk: python -I sf_cols.py <r????sf.ent.gz>"""
import sys, gzip
import gemmi
doc = gemmi.cif.read(sys.argv[1])
print(f"{sys.argv[1].split('/')[-1]}: {len(doc)} blokk(er)")
for b in doc:
    items = [it for it in b if it.loop is not None and any(t.startswith('_refln.') for t in it.loop.tags)]
    for it in items:
        tags = [t for t in it.loop.tags]
        print(f"  blokk {b.name}: refln-loop med {it.loop.length()} rader; kolonner: {', '.join(t.replace('_refln.', '') for t in tags)}")
    cell = b.find_values('_cell.length_a')
    if cell: print("  cell a:", cell[0], "| symmetri:", b.find_values('_symmetry.space_group_name_H-M') or b.find_values('_space_group.name_H-M_alt'))
