"""Sjekk av FTN-nummerering rundt ferroksidasesenteret og Asn106 (kun lesing).

Bruk: python -I fc_check.py <sti til .cif.gz> <kjede>
"""
import sys
import numpy as np
import gemmi


def main() -> None:
    path, chain_id = sys.argv[1], sys.argv[2]
    st = gemmi.read_structure(path)
    st.setup_entities()
    model = st[0]
    chain = model[chain_id]
    res_by_num = {r.seqid.num: r for r in chain if r.het_flag == 'A'}

    print(f"== {st.name} kjede {chain_id}: {len(res_by_num)} aminosyrer, auth {min(res_by_num)}..{max(res_by_num)}")
    probe = [23, 30, 57, 58, 61, 103, 104, 105, 106, 107, 108, 137]
    print("   rester ved utvalgte auth-numre:", " ".join(f"{res_by_num[n].name}{n}" for n in probe if n in res_by_num))

    # alle Fe i asymmetrisk enhet
    fes = []
    for ch in model:
        for r in ch:
            if r.name == 'FE':
                fes.append((ch.name, r.seqid.num, np.array(r[0].pos.tolist())))
    print(f"   Fe i asymmetrisk enhet: {len(fes)}")

    # nærmeste Fe til kjede-ligandene
    lig_atoms = []
    for n in (23, 30, 57, 58, 61, 103, 106, 137):
        r = res_by_num.get(n)
        if r is None:
            continue
        for a in r:
            if a.element.name in ('O', 'N'):
                lig_atoms.append((f"{r.name}{n}:{a.name}", np.array(a.pos.tolist())))
    for fch, fnum, fpos in fes:
        d = sorted(((float(np.linalg.norm(fpos - p)), lab) for lab, p in lig_atoms))[:5]
        if d[0][0] < 3.5:
            print(f"   Fe {fch}{fnum}: nærmeste ligandatomer i kjede {chain_id}: " + ", ".join(f"{lab} {dist:.2f} Å" for dist, lab in d))


if __name__ == "__main__":
    main()
