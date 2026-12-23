"""Er de 24 kjedene i 8CU8 identiske kopier? (kun lesing)

For hver kjede: superponer alle Cα på kjede A og skriv RMSD for hele kjeden og for utvalgte rester (alle tungatomer, etter samme superponering).
Bruk: python -I chain_copies_check.py <8cu8.cif.gz> <rest1> [rest2 ...]
"""
import sys
import numpy as np
import gemmi


def main():
    st = gemmi.read_structure(sys.argv[1])
    wanted = [int(x) for x in sys.argv[2:]]
    model = st[0]
    chains = [c for c in model if len(c) > 100]
    ref = chains[0]

    def ca_list(ch):
        return [(r.seqid.num, r['CA'][0].pos) for r in ch if r.het_flag == 'A' and r.find_atom('CA', '*')]

    ref_ca = {n: p for n, p in ca_list(ref)}
    print(f"kjeder: {len(chains)}; referanse {ref.name}")
    print("kjede  RMSD(CA, hel)  " + "  ".join(f"RMSD(rest {w})" for w in wanted))
    for ch in chains[1:]:
        cur = {n: p for n, p in ca_list(ch)}
        common = sorted(set(ref_ca) & set(cur))
        sup = gemmi.superpose_positions([ref_ca[n] for n in common], [cur[n] for n in common])
        out = [f"{ch.name:>5s}  {sup.rmsd:12.3f}"]
        for w in wanted:
            r0 = next((r for r in ref if r.seqid.num == w and r.het_flag == 'A'), None)
            r1 = next((r for r in ch if r.seqid.num == w and r.het_flag == 'A'), None)
            if r0 is None or r1 is None:
                out.append("          –")
                continue
            names = [a.name for a in r0 if a.element.name != 'H']
            d2 = []
            for nm in names:
                a0 = r0.find_atom(nm, '*')
                a1 = r1.find_atom(nm, '*')
                if a0 and a1:
                    v = sup.transform.apply(a1.pos)
                    p1 = gemmi.Position(v.x, v.y, v.z)
                    d2.append(a0.pos.dist(p1) ** 2)
            out.append(f"{np.sqrt(np.mean(d2)):14.3f}" if d2 else "          –")
        print("  ".join(out))


if __name__ == "__main__":
    main()
