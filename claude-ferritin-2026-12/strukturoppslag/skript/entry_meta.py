"""Skriver tittel, kildeorganisme og metode for mmCIF-filer (kun lesing).

Bruk: python -I entry_meta.py <fil1.cif.gz> [fil2.cif.gz ...]
"""
import sys
import gemmi


def main():
    for p in sys.argv[1:]:
        doc = gemmi.cif.read(p)
        b = doc.sole_block()
        title = b.find_value('_struct.title') or '?'
        org = set()
        for tag in ('_entity_src_gen.pdbx_gene_src_scientific_name', '_entity_src_nat.pdbx_organism_scientific',
                    '_pdbx_entity_src_syn.organism_scientific'):
            col = b.find_values(tag)
            if col:
                for v in col:
                    org.add(gemmi.cif.as_string(v))
        meth = b.find_value('_exptl.method') or '?'
        res = b.find_value('_refine.ls_d_res_high') or b.find_value('_em_3d_reconstruction.resolution') or '?'
        print(f"{b.name}\t{gemmi.cif.as_string(title)[:80]}\t{'; '.join(sorted(org)) or '?'}\t{gemmi.cif.as_string(meth)}\t{res}")


if __name__ == '__main__':
    main()
