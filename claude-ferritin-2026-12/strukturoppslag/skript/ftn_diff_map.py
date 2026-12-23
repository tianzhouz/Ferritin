"""Kartlegging av forskjeller mellom FTN-1 og FTN-2 i 3D (kun lesing, ingen nedlasting).

Bruk:
  python -I ftn_diff_map.py <FTN-2 hel kapsel .cif.gz (8CU8)> <FTN-2 .cif.gz (7URH)> <FTN-1 .cif.gz (7USN)> <HuHF .cif.gz (3AJO)> <utfil.tsv>

Metode (alle terskler er valgt her og er dokumentert i utskriften):
  * Sekvensene hentes fra entitetene i de deponerte filene og alignes globalt (BLOSUM62, gap -10/-0,5).
  * FTN-nummerering = auth_seq_id. HuHF-nummer = posisjon i 3AJO-entiteten (1-basert), via aligneringen.
  * Geometri fra 8CU8 (alle 24 kjeder i asymmetrisk enhet): kapselsenter = gjennomsnitt av alle CA.
    Trefoldsakse for en kjede = linjen fra senteret gjennom sentroiden til de tre nærmeste CA(118).
    Firefoldsakse = linjen fra senteret gjennom sentroiden til de fire nærmeste CA(158).
  * For hver rest i hver kjede: minste tungatomavstand til egen trefoldsakse (d3) og firefoldsakse (d4),
    til kjedens Fe (dFe), til kapselsenteret (r_min), samt om resten berører en annen kjede (<= 4,0 A).
    Verdiene midles over de 24 kjedene (symmetriekvivalente kopier; ikke uavhengige replikater).
"""
import sys
import numpy as np
import gemmi
from scipy.spatial import cKDTree
from Bio import Align
from Bio.Align import substitution_matrices

THR_FE = 8.0      # A: "nær ferroksidasesenteret (Fe)"
THR_AXIS = 8.0    # A: "kler trefolds-/firefoldskanalen"
THR_IFACE = 4.0   # A: kontakt mellom kjeder
HEAVY = lambda a: a.element.name not in ('H', 'D')


def seq_of(path):
    st = gemmi.read_structure(path)
    st.setup_entities()
    for e in st.entities:
        if e.entity_type == gemmi.EntityType.Polymer:
            return gemmi.one_letter_code(e.full_sequence)
    raise RuntimeError('ingen polymer')


def load_cage(path):
    st = gemmi.read_structure(path)
    st.setup_entities()
    chains = []
    for ch in st[0]:
        res, fe = {}, None
        for r in ch:
            if r.name == 'FE':
                fe = np.array(r[0].pos.tolist())
            elif r.het_flag == 'A':
                xyz = np.array([a.pos.tolist() for a in r if HEAVY(a)])
                names = [a.name for a in r if HEAVY(a)]
                res[r.seqid.num] = (r.name, xyz, names)
        if len(res) > 100 and fe is not None:
            chains.append((ch.name, res, fe))
    return chains


def main():
    cage_p, ftn2_p, ftn1_p, huhf_p, out_p = sys.argv[1:6]
    s2, s1, sh = seq_of(ftn2_p), seq_of(ftn1_p), seq_of(huhf_p)

    al = Align.PairwiseAligner()
    al.substitution_matrix = substitution_matrices.load('BLOSUM62')
    al.mode = 'global'
    al.open_gap_score, al.extend_gap_score = -10.0, -0.5
    a12 = al.align(s1, s2)[0]
    a2h = al.align(s2, sh)[0]

    def pairs(aln):
        out = {}
        for (a0, a1), (b0, b1) in zip(*aln.aligned):
            for i in range(a1 - a0):
                out[a0 + i] = b0 + i
        return out

    m12 = pairs(a12)        # indeks i FTN-1 -> indeks i FTN-2
    m2h = pairs(a2h)        # indeks i FTN-2 -> indeks i HuHF
    n_al = len(m12)
    ident = sum(1 for i, j in m12.items() if s1[i] == s2[j])
    print(f"FTN-1 lengde {len(s1)}, FTN-2 lengde {len(s2)}; alignerte posisjoner {n_al}; identiske {ident} "
          f"({100*ident/n_al:.1f} % av alignerte; gap-posisjoner: {len(s1)-n_al}/{len(s2)-n_al})")
    ident_h = sum(1 for i, j in m2h.items() if s2[i] == sh[j])
    print(f"FTN-2 vs HuHF: identiske {ident_h}/{len(m2h)} ({100*ident_h/len(m2h):.1f} %)")

    chains = load_cage(cage_p)
    print(f"kjeder i kapsel-fil: {len(chains)}")
    allca = np.array([res[n][1][res[n][2].index('CA')] for _, res, _ in chains for n in res if 'CA' in res[n][2]])
    c = allca.mean(axis=0)
    print(f"kapselsenter {np.round(c,1)}; gj.snitt avstand CA-senter {np.linalg.norm(allca-c,axis=1).mean():.1f} A")

    def ca(res, n):
        return res[n][1][res[n][2].index('CA')]
    ca118 = np.array([ca(r, 118) for _, r, _ in chains])
    ca158 = np.array([ca(r, 158) for _, r, _ in chains])
    t3, t4 = cKDTree(ca118), cKDTree(ca158)

    # alle atomer for kontaktsøk
    pts, owner = [], []
    for k, (_, res, _) in enumerate(chains):
        for n in res:
            for x in res[n][1]:
                pts.append(x); owner.append((k, n))
    pts = np.array(pts)
    tall = cKDTree(pts)

    def perp(x, u):
        v = x - c
        return np.linalg.norm(v - np.outer(v @ u, u), axis=1), v @ u

    acc = {}   # restnummer -> liste av dicts
    for k, (name, res, fe) in enumerate(chains):
        _, i3 = t3.query(ca118[k], k=3)
        _, i4 = t4.query(ca158[k], k=4)
        u3 = ca118[i3].mean(axis=0) - c; u3 /= np.linalg.norm(u3)
        u4 = ca158[i4].mean(axis=0) - c; u4 /= np.linalg.norm(u4)
        for n, (rn, xyz, names) in res.items():
            p3, s3 = perp(xyz, u3); p4, s4 = perp(xyz, u4)
            d3 = p3[s3 > 0].min() if (s3 > 0).any() else np.nan
            d4 = p4[s4 > 0].min() if (s4 > 0).any() else np.nan
            dfe = np.linalg.norm(xyz - fe, axis=1).min()
            rmin = np.linalg.norm(xyz - c, axis=1).min()
            rmax = np.linalg.norm(xyz - c, axis=1).max()
            iface = False
            for x in xyz:
                for j in tall.query_ball_point(x, THR_IFACE):
                    if owner[j][0] != k:
                        iface = True; break
                if iface: break
            acc.setdefault(n, []).append((rn, d3, d4, dfe, rmin, rmax, iface))

    rows = []
    allrmin = [np.mean([t[4] for t in v]) for v in acc.values()]
    print(f"radiell avstand (nærmeste atom i hver rest, gj.snitt over kjeder): min {min(allrmin):.1f} A, "
          f"5-persentil {np.percentile(allrmin,5):.1f}, median {np.median(allrmin):.1f}, maks {max(allrmin):.1f}")
    r_in = np.percentile(allrmin, 5)
    for i1, i2 in sorted(m12.items()):
        if s1[i1] == s2[i2]:
            continue
        auth = i2 + 2     # kontrollert under
        if auth not in acc:
            continue
        v = acc[auth]
        d3 = np.nanmean([t[1] for t in v]); d4 = np.nanmean([t[2] for t in v]); dfe = np.mean([t[3] for t in v])
        rmin = np.mean([t[4] for t in v]); iface = np.mean([t[6] for t in v])
        tags = []
        if dfe <= THR_FE: tags.append('FC-nær')
        if d3 <= THR_AXIS: tags.append('trefold')
        if d4 <= THR_AXIS: tags.append('firefold')
        if rmin <= r_in + 3.0: tags.append('hulromsvendt')
        if iface > 0.5: tags.append('grenseflate')
        if not tags: tags.append('annet')
        hh = m2h.get(i2)
        hu = f"{sh[hh]}{hh+1}" if hh is not None else '-'
        rows.append((auth, s1[i1], s2[i2], hu, dfe, d3, d4, rmin, iface, ','.join(tags), v[0][0]))

    # kontroll av nummereringsantakelsen (auth = indeks + 2)
    _, res0, _ = chains[0]
    bad = [(a, rn, s2[a-2]) for (a, _, _, _, _, _, _, _, _, _, rn) in rows
           if gemmi.find_tabulated_residue(rn) is None or gemmi.find_tabulated_residue(rn).one_letter_code.upper() != s2[a-2]]
    print(f"nummereringskontroll (auth = indeks+2, FTN-2): avvik {len(bad)}")

    rows.sort(key=lambda r: r[0])
    with open(out_p, 'w') as f:
        f.write("auth_FTN\tFTN1\tFTN2\tHuHF(rest+nr)\td_Fe(A)\td_trefoldsakse(A)\td_firefoldsakse(A)\tr_min_fra_senter(A)\tandel_grenseflate\tregion\n")
        for r in rows:
            f.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\t{r[4]:.1f}\t{r[5]:.1f}\t{r[6]:.1f}\t{r[7]:.1f}\t{r[8]:.2f}\t{r[9]}\n")
    print(f"\nforskjeller FTN-1 vs FTN-2: {len(rows)} posisjoner skrevet til {out_p}")
    from collections import Counter
    cnt = Counter(t for r in rows for t in r[9].split(','))
    print("region-telling (en rest kan ha flere merker):", dict(cnt))
    print("\nauth FTN1>FTN2 HuHF  dFe  d3  d4  rmin iface region")
    for r in rows:
        print(f"{r[0]:>4} {r[1]}>{r[2]}  {r[3]:>6} {r[4]:5.1f} {r[5]:5.1f} {r[6]:5.1f} {r[7]:5.1f} {r[8]:.2f} {r[9]}")


if __name__ == '__main__':
    main()
