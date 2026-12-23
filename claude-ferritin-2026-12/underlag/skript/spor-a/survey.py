"""Overblikk: assemblies, kjeder, metaller og rester rundt Asn106 (kun lesing).

Bruk: python3 -I survey.py <cif.gz> <offset_Asn106_auth> [<offset2> ...]
Det andre argumentet er auth-nummeret som tilsvarer FTN-Asn106 i oppføringen
(106 for FTN, 110 for HuHF). Resterende argumenter ignoreres.
"""
import sys
import collections
import gemmi


def main() -> None:
    path = sys.argv[1]
    n106 = int(sys.argv[2])
    st = gemmi.read_structure(path)
    st.setup_entities()
    m = st[0]
    print(f"== {st.name} | {st.spacegroup_hm} | {st.resolution:.2f} A | kjeder i ASU: {len(m)}")
    for a in st.assemblies:
        gens = [(list(g.chains), len(g.operators)) for g in a.generators]
        print(f"   assembly {a.name}: {a.oligomeric_details}; gen = {gens}")
    seq_print = collections.OrderedDict()
    for ch in m:
        poly = [r for r in ch if r.het_flag == 'A']
        if not poly:
            continue
        key = ''.join(gemmi.find_tabulated_residue(r.name).one_letter_code.upper() for r in poly)
        seq_print.setdefault(key, []).append(ch.name)
    for k, v in seq_print.items():
        print(f"   sekvens ({len(k)} rester) kjeder {','.join(v)}")
    # metaller og ligander
    metals = collections.Counter()
    for ch in m:
        for r in ch:
            if r.het_flag == 'H' and r.name not in ('HOH', 'DOD'):
                metals[(ch.name, r.name)] += 1
    per_name = collections.defaultdict(list)
    for (c, n), k in sorted(metals.items()):
        per_name[n].append(f"{c}x{k}")
    for n, lst in per_name.items():
        print(f"   hetero {n}: {' '.join(lst)}")
    # sidekjede-sammenligning rundt 106
    print("   rester rundt Asn106-ekvivalent (kjede: rest104..108):")
    for ch in m:
        d = {r.seqid.num: r.name for r in ch if r.het_flag == 'A'}
        if n106 in d:
            span = ' '.join(f"{d.get(n, '---')}{n}" for n in range(n106 - 2, n106 + 3))
            print(f"      {ch.name}: {span}")
    # Hva sier mmCIF om symmetri-operasjoner?
    print("   NCS-operasjoner:", len(st.ncs))


if __name__ == "__main__":
    main()
