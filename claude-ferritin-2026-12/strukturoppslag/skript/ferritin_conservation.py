"""Konservering på utvalgte FTN-posisjoner blant ferritin-lignende sekvenser i PDB (kun lesing).

Bruk: python -I ferritin_conservation.py <pdb_seqres.txt.gz> <FTN-2 .cif.gz (7URH)> <FTN-1 .cif.gz (7USN)> <HuHF .cif.gz (3AJO)> <ut-prefiks>

Metode:
  * Hent alle proteinkjeder fra pdb_seqres med lengde 120-260 og navn som matcher ferritin|bacterioferritin|ftn.
  * Fjern identiske sekvenser. Align hver mot FTN-2 (7URH-entiteten; BLOSUM62, gap -10/-0,5, frie endegap).
    Behold sekvenser med >= 120 alignerte posisjoner og >= 30 % identitet til FTN-2.
  * FTN-nummerering = auth_seq_id = indeks + 2 i FTN-2-entiteten.
  * "H-lik" = minst 6 av 7 ferroksidaseposisjoner (FTN 23, 30, 57, 58, 61, 103, 137) er E, Y, E, E, H, E, Q.
  * Klynger (>= 95 % identitet over felles alignerte posisjoner) reduserer overrepresentasjon av punktmutanter.
Tallene gjelder PDB-utvalget (artsskjevt: mye menneske, hest, mus og bakterier), ikke ferritinfamilien generelt.
"""
import sys, gzip, re
from collections import Counter, defaultdict
import numpy as np
import gemmi
from Bio import Align
from Bio.Align import substitution_matrices

POS_OF_INTEREST = [22, 23, 30, 57, 58, 60, 61, 103, 104, 105, 106, 107, 108, 118, 119, 127, 128, 130,
                   135, 137, 139, 154, 158, 162, 166, 167]
FC_POS = [23, 30, 57, 58, 61, 103, 137]
FC_REF = "EYEEHEQ"


def seq_of(path):
    st = gemmi.read_structure(path)
    st.setup_entities()
    for e in st.entities:
        if e.entity_type == gemmi.EntityType.Polymer:
            return gemmi.one_letter_code(e.full_sequence)


def parse_seqres(path):
    out, hdr = [], None
    with gzip.open(path, 'rt') as f:
        for line in f:
            if line.startswith('>'):
                hdr = line.strip()
            else:
                m = re.match(r'>(\w+)_(\S+) mol:(\w+) length:(\d+)\s+(.*)', hdr)
                if m and m.group(3) == 'protein' and 120 <= int(m.group(4)) <= 260 \
                        and re.search(r'ferritin|ftn', m.group(5), re.I):
                    out.append((m.group(1), m.group(5), line.strip()))
    return out


def main():
    seqres_p, ftn2_p, ftn1_p, huhf_p, prefix = sys.argv[1:6]
    ref, ftn1, huhf = seq_of(ftn2_p), seq_of(ftn1_p), seq_of(huhf_p)
    n = len(ref)
    idx = lambda auth: auth - 2

    recs = parse_seqres(seqres_p)
    uniq = defaultdict(list)
    for pid, name, s in recs:
        uniq[s].append((pid, name))
    print(f"ferritin-lignende kjeder i pdb_seqres: {len(recs)}; unike sekvenser: {len(uniq)}")

    al = Align.PairwiseAligner()
    al.substitution_matrix = substitution_matrices.load('BLOSUM62')
    al.mode = 'global'
    al.open_gap_score, al.extend_gap_score = -10.0, -0.5
    al.end_gap_score = 0.0

    kept = []   # (sekvens, mappet array, identitet, dekning)
    for s, who in uniq.items():
        a = al.align(ref, s)[0]
        mapped = np.full(n, '-', dtype='<U1')
        ident = cols = 0
        for (r0, r1), (q0, q1) in zip(*a.aligned):
            for k in range(r1 - r0):
                mapped[r0 + k] = s[q0 + k]
                cols += 1
                ident += (s[q0 + k] == ref[r0 + k])
        if cols >= 120 and ident / cols >= 0.30:
            kept.append((s, mapped, ident / cols, cols, who))
    print(f"sekvenser med >=120 alignerte posisjoner og >=30 % identitet til FTN-2: {len(kept)}")

    def fc_motif(m):
        return ''.join(m[idx(p)] for p in FC_POS)
    def h_like(m):
        return sum(1 for a, b in zip(fc_motif(m), FC_REF) if a == b) >= 6

    # klynging (grådig, >= 95 % over felles posisjoner)
    arr = np.array([[ord(c) for c in k[1]] for k in kept], dtype=np.int32)
    gap = ord('-')
    reps, members = [], []
    for i in range(len(kept)):
        placed = False
        for j, r in enumerate(reps):
            both = (arr[i] != gap) & (arr[r] != gap)
            if both.sum() >= 100 and (arr[i][both] == arr[r][both]).mean() >= 0.95:
                members[j].append(i); placed = True; break
        if not placed:
            reps.append(i); members.append([i])
    print(f"klynger ved 95 % identitet: {len(reps)}")
    hl = [r for r in reps if h_like(kept[r][1])]
    print(f"  av dem H-lik ferroksidasemotiv (>=6/7 EYEEHEQ): {len(hl)}")

    def dist(sel, p):
        c = Counter(kept[r][1][idx(p)] for r in sel)
        return c
    rows = []
    for p in POS_OF_INTEREST:
        i = idx(p)
        f1 = ftn1[i]; f2 = ref[i]
        ca, ch = dist(reps, p), dist(hl, p)
        fmt = lambda c: ';'.join(f"{k}:{v}" for k, v in c.most_common(6))
        rows.append((p, f1, f2, len(reps), fmt(ca), len(hl), fmt(ch)))
    with open(prefix + '_conservation.tsv', 'w') as f:
        f.write("FTN_pos\tFTN1\tFTN2\tn_klynger_alle\tfordeling_alle\tn_klynger_H_lik\tfordeling_H_lik\n")
        for r in rows:
            f.write('\t'.join(str(x) for x in r) + '\n')
    print("\nFTN  FTN1 FTN2 | alle klynger | H-like klynger")
    for r in rows:
        print(f"{r[0]:>4}   {r[1]}    {r[2]}   | {r[4]:<40} | {r[6]}")

    # hvem har Asn106 og hvem har Gly60 blant H-like?
    for p, want in ((106, 'N'), (60, 'G'), (105, 'A'), (104, 'R')):
        ex = []
        for r in hl:
            if kept[r][1][idx(p)] == want:
                pid, name = kept[r][4][0]
                ex.append(f"{pid}({name[:28]})")
        print(f"\nH-like klynger med {want} ved FTN {p}: {len(ex)}; eksempler: {ex[:12]}")

    # konsensusanalyse for ALLE FTN-1/FTN-2-forskjeller
    print(f"\nKonsensus blant H-like klynger (n={len(hl)}): hvor vanlig er FTN-1- og FTN-2-resten ved hver forskjell?")
    out = []
    for i in range(n):
        if ftn1[i] == ref[i]:
            continue
        p = i + 2
        c = dist(hl, p)
        c1, c2 = c.get(ftn1[i], 0), c.get(ref[i], 0)
        top, ntop = c.most_common(1)[0]
        who = 'FTN-1 sjeldnere' if c1 < c2 else ('FTN-2 sjeldnere' if c2 < c1 else 'lik')
        out.append((p, ftn1[i], c1, ref[i], c2, top, ntop, who))
    with open(prefix + '_consensus_all.tsv', 'w') as f:
        f.write("FTN_pos\tFTN1\tn_FTN1_rest\tFTN2\tn_FTN2_rest\tvanligste\tn_vanligste\tsjeldnest\n")
        for o in out:
            f.write('\t'.join(str(x) for x in o) + '\n')
    nf1 = sum(1 for o in out if o[7] == 'FTN-1 sjeldnere')
    nf2 = sum(1 for o in out if o[7] == 'FTN-2 sjeldnere')
    print(f"posisjoner der FTN-1-resten er sjeldnere: {nf1}; FTN-2-resten sjeldnere: {nf2}; lik: {len(out)-nf1-nf2}")
    print("FTN  FTN1(n) FTN2(n) vanligste  sjeldnest")
    for o in out:
        print(f"{o[0]:>4}  {o[1]}({o[2]:>2})   {o[3]}({o[4]:>2})   {o[5]}({o[6]:>2})   {o[7]}")

    # mal for hvor like FTN-1 og FTN-2 er H-lignende motiv
    print("\nFC-motiv FTN-1:", ''.join(ftn1[idx(p)] for p in FC_POS), " FTN-2:", ''.join(ref[idx(p)] for p in FC_POS))


if __name__ == '__main__':
    main()
