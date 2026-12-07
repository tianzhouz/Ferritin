import csv
import json
import os
import re
from collections import Counter, defaultdict

BASE_DIR = r"C:\Users\realm\.gemini\antigravity\scratch\Honours_Ferritin_Pipeline\pan_mucorales"
DATA_DIR = r"C:\Users\realm\.gemini\antigravity\brain\95d0e784-a977-49e4-9679-a3cd1f5ea3f2\scratch\data"

# Compact standard BLOSUM62 matrix
BLOSUM62_ALPH = "ARNDCQEGHILKMFPSTWYVBZX*"
BLOSUM62_ROWS = [
    [ 4,-1,-2,-2, 0,-1,-1, 0,-2,-1,-1,-1,-1,-2,-1, 1, 0,-3,-2, 0,-2,-1, 0,-4],
    [-1, 5, 0,-2,-3, 1, 0,-2, 0,-3,-2, 2,-1,-3,-2,-1,-1,-3,-2,-3,-1, 0,-1,-4],
    [-2, 0, 6, 1,-3, 0, 0, 0, 1,-3,-3, 0,-2,-3,-2, 1, 0,-4,-2,-3, 3, 0,-1,-4],
    [-2,-2, 1, 6,-3, 0, 2,-1,-1,-3,-4,-1,-3,-3,-1, 0,-1,-4,-3,-3, 4, 1,-1,-4],
    [ 0,-3,-3,-3, 9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1,-3,-3,-2,-4],
    [-1, 1, 0, 0,-3, 5, 2,-2, 0,-3,-2, 1, 0,-3,-1, 0,-1,-2,-1,-2, 0, 3,-1,-4],
    [-1, 0, 0, 2,-4, 2, 5,-2, 0,-3,-3, 1,-2,-3,-1, 0,-1,-3,-2,-2, 1, 4,-1,-4],
    [ 0,-2, 0,-1,-3,-2,-2, 6,-2,-4,-4,-2,-3,-3,-2, 0,-2,-2,-3,-3,-1,-2,-1,-4],
    [-2, 0, 1,-1,-3, 0, 0,-2, 8,-3,-3,-1,-2,-1,-2,-1,-2,-2, 2,-3, 0, 0,-1,-4],
    [-1,-3,-3,-3,-1,-3,-3,-4,-3, 4, 2,-3, 1, 0,-3,-2,-1,-3,-1, 3,-3,-3,-1,-4],
    [-1,-2,-3,-4,-1,-2,-3,-4,-3, 2, 4,-2, 2, 0,-3,-2,-1,-2,-1, 1,-4,-3,-1,-4],
    [-1, 2, 0,-1,-3, 1, 1,-2,-1,-3,-2, 5,-1,-3,-1, 0,-1,-3,-2,-2, 0, 1,-1,-4],
    [-1,-1,-2,-3,-1, 0,-2,-3,-2, 1, 2,-1, 5, 0,-2,-1,-1,-1,-1, 1,-3,-1,-1,-4],
    [-2,-3,-3,-3,-2,-3,-3,-3,-1, 0, 0,-3, 0, 6,-4,-2,-2, 1, 3,-1,-3,-3,-1,-4],
    [-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4, 7,-1,-1,-4,-3,-2,-2,-1,-2,-4],
    [ 1,-1, 1, 0,-1, 0, 0, 0,-1,-2,-2, 0,-1,-2,-1, 4, 1,-3,-2,-2, 0, 0, 0,-4],
    [ 0,-1, 0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1, 1, 5,-2,-2, 0,-1,-1, 0,-4],
    [-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1, 1,-4,-3,-2,11, 2,-3,-4,-3,-2,-4],
    [-2,-2,-2,-3,-2,-1,-2,-3, 2,-1,-1,-2,-1, 3,-3,-2,-2, 2, 7,-1,-3,-2,-1,-4],
    [ 0,-3,-3,-3,-1,-2,-2,-3,-3, 3, 1,-2, 1,-1,-2,-2, 0,-3,-1, 4,-3,-2,-1,-4],
    [-2,-1, 3, 4,-3, 0, 1,-1, 0,-3,-4, 0,-3,-3,-2, 0,-1,-4,-3,-3, 4, 1,-1,-4],
    [-1, 0, 0, 1,-3, 3, 4,-2, 0,-3,-3, 1,-1,-3,-1, 0,-1,-3,-2,-2, 1, 4,-1,-4],
    [ 0,-1,-1,-1,-2,-1,-1,-1,-1,-1,-1,-1,-1,-1,-2, 0, 0,-2,-1,-1,-1,-1,-1,-4],
    [-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4, 1],
]
B62 = {}
for i, a in enumerate(BLOSUM62_ALPH):
    for j, b in enumerate(BLOSUM62_ALPH):
        B62[(a, b)] = BLOSUM62_ROWS[i][j]


def gotoh_align(s1, s2, gap_open=-10, gap_ext=-1):
    """Affine-gap global alignment (Gotoh)."""
    m, n = len(s1), len(s2)
    NEG = -10**9
    M = [[NEG] * (n + 1) for _ in range(m + 1)]
    X = [[NEG] * (n + 1) for _ in range(m + 1)]  # gap in s2
    Y = [[NEG] * (n + 1) for _ in range(m + 1)]  # gap in s1
    pM = [[0] * (n + 1) for _ in range(m + 1)]
    pX = [[0] * (n + 1) for _ in range(m + 1)]
    pY = [[0] * (n + 1) for _ in range(m + 1)]
    M[0][0] = 0
    for i in range(1, m + 1):
        X[i][0] = gap_open + (i - 1) * gap_ext
        pX[i][0] = 1
    for j in range(1, n + 1):
        Y[0][j] = gap_open + (j - 1) * gap_ext
        pY[0][j] = 2

    for i in range(1, m + 1):
        c1 = s1[i - 1]
        Mi, Mi1 = M[i], M[i - 1]
        Xi, Xi1 = X[i], X[i - 1]
        Yi, Yi1 = Y[i], Y[i - 1]
        pMi, pXi, pYi = pM[i], pX[i], pY[i]
        for j in range(1, n + 1):
            c2 = s2[j - 1]
            sc = B62.get((c1, c2), -1)
            # M
            best, src = Mi1[j - 1], 0
            if Xi1[j - 1] > best:
                best, src = Xi1[j - 1], 1
            if Yi1[j - 1] > best:
                best, src = Yi1[j - 1], 2
            Mi[j] = best + sc
            pMi[j] = src
            # X (up)
            v0 = Mi1[j] + gap_open
            v1 = Xi1[j] + gap_ext
            v2 = Yi1[j] + gap_open
            if v1 >= v0 and v1 >= v2:
                Xi[j], pXi[j] = v1, 1
            elif v0 >= v2:
                Xi[j], pXi[j] = v0, 0
            else:
                Xi[j], pXi[j] = v2, 2
            # Y (left)
            v0 = Mi[j - 1] + gap_open
            v1 = Xi[j - 1] + gap_open
            v2 = Yi[j - 1] + gap_ext
            if v2 >= v0 and v2 >= v1:
                Yi[j], pYi[j] = v2, 2
            elif v0 >= v1:
                Yi[j], pYi[j] = v0, 0
            else:
                Yi[j], pYi[j] = v1, 1

    i, j = m, n
    vals = [(M[m][n], 0), (X[m][n], 1), (Y[m][n], 2)]
    state = max(vals)[1]
    a1, a2 = [], []
    while i > 0 or j > 0:
        if state == 0:
            ns = pM[i][j]
            a1.append(s1[i - 1])
            a2.append(s2[j - 1])
            i -= 1
            j -= 1
            state = ns
        elif state == 1:
            ns = pX[i][j]
            a1.append(s1[i - 1])
            a2.append("-")
            i -= 1
            state = ns
        else:
            ns = pY[i][j]
            a1.append("-")
            a2.append(s2[j - 1])
            j -= 1
            state = ns
    a1 = "".join(reversed(a1))
    a2 = "".join(reversed(a2))
    matches = sum(1 for x, y in zip(a1, a2) if x == y and x != "-")
    aligned = sum(1 for x, y in zip(a1, a2) if x != "-" and y != "-")
    pid = 100.0 * matches / max(1, min(len(s1), len(s2)))
    return a1, a2, pid


def read_fasta_seq(path):
    with open(path, encoding="utf-8") as f:
        return "".join(l.strip() for l in f if l.strip() and not l.startswith(">"))


def map_ref_positions(ref_aln, tgt_aln):
    """Return dict: 1-based ref pos -> (tgt_aa, 1-based tgt pos or None)."""
    res = {}
    r_pos = 0
    t_pos = 0
    for rc, tc in zip(ref_aln, tgt_aln):
        if rc != "-":
            r_pos += 1
        if tc != "-":
            t_pos += 1
        if rc != "-":
            res[r_pos] = (tc, t_pos if tc != "-" else None)
    return res


def extract_field_list(entry, db_name):
    out = []
    for x in entry.get("uniProtKBCrossReferences", []):
        if x.get("database") == db_name:
            out.append(x.get("id", ""))
    return out


def extract_gene_orf(entry):
    names = []
    for g in entry.get("genes", []):
        if g.get("geneName"):
            names.append(g["geneName"].get("value", ""))
        for o in g.get("orfNames", []):
            names.append(o.get("value", ""))
        for l in g.get("orderedLocusNames", []):
            names.append(l.get("value", ""))
    return ";".join([x for x in names if x])


def extract_protein_name(entry):
    pd = entry.get("proteinDescription", {})
    for key in ("recommendedName", "submissionNames"):
        val = pd.get(key)
        if isinstance(val, dict) and val.get("fullName"):
            return val["fullName"].get("value", "")
        if isinstance(val, list) and val and val[0].get("fullName"):
            return val[0]["fullName"].get("value", "")
    return ""


def main():
    ref_pblak = read_fasta_seq(os.path.join(DATA_DIR, "A0A162U993.fasta"))
    ref_ftna = read_fasta_seq(os.path.join(DATA_DIR, "P0A998.fasta"))
    ref_huhf = read_fasta_seq(os.path.join(DATA_DIR, "P02794.fasta"))

    # Merge PF00210 + expanded query deduplicated by primaryAccession
    entries_by_acc = {}
    for fname in ("all_mucorales_pf00210.json", "all_mucorales_expanded.json"):
        p = os.path.join(BASE_DIR, fname)
        if not os.path.exists(p):
            continue
        with open(p, encoding="utf-8") as f:
            data = json.load(f)
        for e in data.get("results", []):
            entries_by_acc[e["primaryAccession"]] = e

    print(f"Total unique Mucorales UniProt ferritin hits loaded: {len(entries_by_acc)}")

    # Reference diagnostic positions in P. blakesleeanus A0A162U993 (1-based)
    # E23, R52, E58, H61, D67, E102, V105, D117, C125, D126, E129, Q136
    REF_SITES = {
        "E23": 23,
        "R52": 52,
        "E58": 58,
        "H61": 61,
        "D67": 67,
        "E102": 102,
        "V105": 105,
        "D117": 117,
        "C125": 125,
        "D126": 126,
        "E129": 129,
        "Q136": 136,
    }
    # Sanity verify reference Pblak sequence at those sites
    for label, pos in REF_SITES.items():
        actual = ref_pblak[pos - 1]
        assert actual == label[0], f"Ref mismatch at {label}: got {actual}"
    print("Verified Pblak A0A162U993 reference sites OK.")

    records = []
    non_canonical = []

    for acc, e in sorted(entries_by_acc.items()):
        seq = e.get("sequence", {}).get("value", "")
        length = len(seq)
        org = e.get("organism", {})
        org_name = org.get("scientificName", "")
        tax_id = org.get("taxonId", "")
        lineage = org.get("lineage", [])
        family = next((x for x in lineage if x.endswith("aceae")), "Unclassified_Mucorales")
        genus = org_name.split()[0] if org_name else "Unknown"
        species = " ".join(org_name.split()[:2]) if len(org_name.split()) >= 2 else org_name
        prot_name = extract_protein_name(e)
        gene_orf = extract_gene_orf(e)
        refseq = ";".join(extract_field_list(e, "RefSeq"))
        proteome = ";".join(extract_field_list(e, "Proteomes"))

        # Skip obvious non-ferritin false positives (e.g., ferritin-like ribonucleotide reductase / huge multi-domain proteins > 260 aa or tiny fragments < 130 aa)
        if length < 130 or length > 260:
            non_canonical.append({
                "accession": acc, "organism": org_name, "family": family,
                "length": length, "protein_name": prot_name, "reason": "length_outside_130_260"
            })
            continue

        a_ref, a_tgt, pid_pblak = gotoh_align(ref_pblak, seq)
        _, _, pid_ftna = gotoh_align(ref_ftna, seq)
        _, _, pid_huhf = gotoh_align(ref_huhf, seq)
        pmap = map_ref_positions(a_ref, a_tgt)

        # If identity to all 3 ferritins < 18%, likely non-ferritin superfamily member
        if max(pid_pblak, pid_ftna, pid_huhf) < 18.0:
            non_canonical.append({
                "accession": acc, "organism": org_name, "family": family,
                "length": length, "protein_name": prot_name,
                "reason": f"low_id(pblak={pid_pblak:.1f},ftna={pid_ftna:.1f},huhf={pid_huhf:.1f})"
            })
            continue

        sites = {k: pmap[pos][0] for k, pos in REF_SITES.items()}
        sites_idx = {k: pmap[pos][1] for k, pos in REF_SITES.items()}

        # C-tail after position homologous to Pblak 165 (end of Helix E)
        e_end_idx = pmap[165][1]
        c_tail = seq[e_end_idx:] if e_end_idx else ""
        c_tail_len = len(c_tail)
        c_tail_charge = sum(1 for c in c_tail if c in "KR") - sum(1 for c in c_tail if c in "DE")

        # Classification
        foc_count = sum([
            sites["E23"] == "E",
            sites["E58"] == "E",
            sites["H61"] == "H",
            sites["E102"] == "E",
            sites["Q136"] == "Q",
        ])

        if pid_ftna > pid_pblak + 3.0 and pid_ftna > 30.0:
            clade = "Bacterial_FtnA_like"
        elif foc_count >= 4 and sites["H61"] == "H" and sites["D126"] in "DE" and sites["E129"] in "DE":
            clade = "Clade_I"
        elif sites["Q136"] in "KR" and sites["E129"] in "KRH" and sites["H61"] != "H":
            clade = "Clade_II"
        elif foc_count <= 2 and sites["E129"] not in "DE":
            clade = "Clade_II_variant"
        else:
            clade = "Atypical_Other"

        rec = {
            "accession": acc,
            "clade": clade,
            "family": family,
            "genus": genus,
            "species": species,
            "organism": org_name,
            "taxon_id": tax_id,
            "length": length,
            "gene_orf": gene_orf,
            "refseq": refseq,
            "proteome": proteome,
            "protein_name": prot_name,
            "pid_pblak": round(pid_pblak, 1),
            "pid_huhf": round(pid_huhf, 1),
            "pid_ftna": round(pid_ftna, 1),
            "foc_intact": f"{foc_count}/5",
            "c_tail_len": c_tail_len,
            "c_tail_charge": c_tail_charge,
            "c_tail_seq": c_tail,
            "sequence": seq,
        }
        for k in REF_SITES:
            rec[f"site_{k}"] = sites[k]
            rec[f"pos_{k}"] = sites_idx[k]
        records.append(rec)

    clade_counts = Counter(r["clade"] for r in records)
    print("\n=== CANONICAL MUCORALES FERRITIN CLASSIFICATION ===")
    for k, v in clade_counts.most_common():
        print(f"  {k:22s}: {v}")
    print(f"  Non-canonical excluded: {len(non_canonical)}")
    for nc in non_canonical:
        print(f"    EXCL {nc['accession']} ({nc['organism']}, {nc['length']} aa): {nc['reason']} | {nc['protein_name']}")

    # Group by exact organism (strain) and also by species
    by_org = defaultdict(list)
    for r in records:
        by_org[r["organism"]].append(r)

    paired_strains = []
    clade1_only = []
    clade2_only = []
    for org_name, items in sorted(by_org.items()):
        c1 = [x for x in items if x["clade"] == "Clade_I"]
        c2 = [x for x in items if x["clade"].startswith("Clade_II")]
        fb = [x for x in items if x["clade"] == "Bacterial_FtnA_like"]
        other = [x for x in items if x["clade"] == "Atypical_Other"]
        fam = items[0]["family"]
        gen = items[0]["genus"]
        sp = items[0]["species"]
        if c1 and c2:
            # Pairwise identity between primary Clade I and primary Clade II
            _, _, pair_pid = gotoh_align(c1[0]["sequence"], c2[0]["sequence"])
            paired_strains.append({
                "family": fam,
                "genus": gen,
                "species": sp,
                "organism": org_name,
                "taxon_id": items[0]["taxon_id"],
                "n_clade_I": len(c1),
                "n_clade_II": len(c2),
                "n_ftna_like": len(fb),
                "clade_I_accs": [x["accession"] for x in c1],
                "clade_I_orfs": [x["gene_orf"] for x in c1],
                "clade_I_refseq": [x["refseq"] for x in c1],
                "clade_I_lens": [x["length"] for x in c1],
                "clade_II_accs": [x["accession"] for x in c2],
                "clade_II_orfs": [x["gene_orf"] for x in c2],
                "clade_II_refseq": [x["refseq"] for x in c2],
                "clade_II_lens": [x["length"] for x in c2],
                "pair_identity_pct": round(pair_pid, 1),
                "clade_I_motifs": {k: c1[0][f"site_{k}"] for k in REF_SITES},
                "clade_II_motifs": {k: c2[0][f"site_{k}"] for k in REF_SITES},
            })
        elif c1:
            clade1_only.append((fam, org_name, [x["accession"] for x in c1], [x["accession"] for x in fb], [x["accession"] for x in other]))
        elif c2:
            clade2_only.append((fam, org_name, [x["accession"] for x in c2]))

    print(f"\n=== STRAIN-MATCHED CO-RETENTION SUMMARY ===")
    print(f"Total Mucorales strains with canonical ferritins: {len(by_org)}")
    print(f"Strains with BOTH Clade I + Clade II pairs:       {len(paired_strains)}")
    print(f"Distinct genera with Clade I + Clade II pairs:    {len(set(x['genus'] for x in paired_strains))} -> {sorted(set(x['genus'] for x in paired_strains))}")
    print(f"Distinct families with Clade I + Clade II pairs:  {len(set(x['family'] for x in paired_strains))} -> {sorted(set(x['family'] for x in paired_strains))}")
    print(f"Clade I-only strains (no Clade II in UniProt):    {len(clade1_only)}")
    print(f"Clade II-only strains (no Clade I in UniProt):    {len(clade2_only)}")

    print("\n--- PAIRED STRAINS ---")
    for p in sorted(paired_strains, key=lambda x: (x["family"], x["organism"])):
        m1, m2 = p["clade_I_motifs"], p["clade_II_motifs"]
        print(f"  [{p['family']:18s}] {p['organism'][:44]:44s} | I={','.join(p['clade_I_accs']):12s} ({p['clade_I_lens']}) | II={','.join(p['clade_II_accs']):12s} ({p['clade_II_lens']}) | id={p['pair_identity_pct']:4.1f}% | II: R52->{m2['R52']} D67->{m2['D67']} Q136->{m2['Q136']} D126->{m2['D126']} E129->{m2['E129']}")

    print("\n--- CLADE I ONLY STRAINS ---")
    for fam, org, c1a, fba, ota in clade1_only:
        print(f"  [{fam:18s}] {org:46s} | I={c1a} | FtnA={fba} | Other={ota}")
    print("\n--- CLADE II ONLY STRAINS ---")
    for fam, org, c2a in clade2_only:
        print(f"  [{fam:18s}] {org:46s} | II={c2a}")

    # Motif conservation statistics across ALL Clade I vs ALL Clade II
    c1_all = [r for r in records if r["clade"] == "Clade_I"]
    c2_all = [r for r in records if r["clade"].startswith("Clade_II")]

    motif_stats = {"Clade_I": {"n": len(c1_all), "sites": {}}, "Clade_II": {"n": len(c2_all), "sites": {}}}
    print("\n=== ORDER-WIDE MOTIF CONSERVATION (ALL CLADE I vs ALL CLADE II) ===")
    for k in REF_SITES:
        cnt1 = Counter(r[f"site_{k}"] for r in c1_all)
        cnt2 = Counter(r[f"site_{k}"] for r in c2_all)
        motif_stats["Clade_I"]["sites"][k] = dict(cnt1.most_common())
        motif_stats["Clade_II"]["sites"][k] = dict(cnt2.most_common())
        print(f"  {k:4s} | Clade I (n={len(c1_all):2d}): {dict(cnt1.most_common())}  ||  Clade II (n={len(c2_all):2d}): {dict(cnt2.most_common())}")

    # C-tail stats
    ct1 = [r["c_tail_len"] for r in c1_all]
    ct2 = [r["c_tail_len"] for r in c2_all]
    cq1 = [r["c_tail_charge"] for r in c1_all]
    cq2 = [r["c_tail_charge"] for r in c2_all]
    print(f"  C-tail len   | Clade I: mean={sum(ct1)/len(ct1):.1f} ({min(ct1)}..{max(ct1)})  ||  Clade II: mean={sum(ct2)/len(ct2):.1f} ({min(ct2)}..{max(ct2)})")
    print(f"  C-tail net q | Clade I: mean={sum(cq1)/len(cq1):+.1f} ({min(cq1):+d}..{max(cq1):+d})  ||  Clade II: mean={sum(cq2)/len(cq2):+.1f} ({min(cq2):+d}..{max(cq2):+d})")

    # Save CSV (all canonical sequences)
    csv_all_path = os.path.join(BASE_DIR, "pan_mucorales_all_canonical_ferritins.csv")
    fieldnames = [
        "accession", "clade", "family", "genus", "species", "organism", "taxon_id", "length",
        "gene_orf", "refseq", "proteome", "pid_pblak", "pid_huhf", "pid_ftna", "foc_intact",
        "c_tail_len", "c_tail_charge"
    ] + [f"site_{k}" for k in REF_SITES] + [f"pos_{k}" for k in REF_SITES]
    with open(csv_all_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore")
        w.writeheader()
        w.writerows(sorted(records, key=lambda x: (x["family"], x["organism"], x["clade"], x["accession"])))

    # Save CSV (strain-matched pairs)
    csv_pairs_path = os.path.join(BASE_DIR, "pan_mucorales_cladeI_cladeII_pairs.csv")
    with open(csv_pairs_path, "w", newline="", encoding="utf-8") as f:
        cols = [
            "family", "genus", "species", "organism", "taxon_id",
            "n_clade_I", "clade_I_accs", "clade_I_orfs", "clade_I_refseq", "clade_I_lens",
            "n_clade_II", "clade_II_accs", "clade_II_orfs", "clade_II_refseq", "clade_II_lens",
            "pair_identity_pct",
            "II_R52", "II_D67", "II_E23", "II_E58", "II_H61", "II_E102", "II_Q136", "II_V105", "II_D117", "II_D126", "II_E129"
        ]
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for p in sorted(paired_strains, key=lambda x: (x["family"], x["organism"])):
            row = {
                "family": p["family"], "genus": p["genus"], "species": p["species"],
                "organism": p["organism"], "taxon_id": p["taxon_id"],
                "n_clade_I": p["n_clade_I"],
                "clade_I_accs": ";".join(p["clade_I_accs"]),
                "clade_I_orfs": ";".join(p["clade_I_orfs"]),
                "clade_I_refseq": ";".join(p["clade_I_refseq"]),
                "clade_I_lens": ";".join(map(str, p["clade_I_lens"])),
                "n_clade_II": p["n_clade_II"],
                "clade_II_accs": ";".join(p["clade_II_accs"]),
                "clade_II_orfs": ";".join(p["clade_II_orfs"]),
                "clade_II_refseq": ";".join(p["clade_II_refseq"]),
                "clade_II_lens": ";".join(map(str, p["clade_II_lens"])),
                "pair_identity_pct": p["pair_identity_pct"],
            }
            for k in ["R52", "D67", "E23", "E58", "H61", "E102", "Q136", "V105", "D117", "D126", "E129"]:
                row[f"II_{k}"] = p["clade_II_motifs"][k]
            w.writerow(row)

    # Save JSON summary
    summary = {
        "total_uniprot_raw": len(entries_by_acc),
        "total_canonical": len(records),
        "non_canonical_excluded": non_canonical,
        "clade_counts": dict(clade_counts),
        "total_strains_with_ferritin": len(by_org),
        "paired_strains_count": len(paired_strains),
        "paired_genera": sorted(set(x["genus"] for x in paired_strains)),
        "paired_families": sorted(set(x["family"] for x in paired_strains)),
        "clade1_only_strains": [{"family": f, "organism": o, "clade_I": c1, "ftna": fb, "other": ot} for f, o, c1, fb, ot in clade1_only],
        "clade2_only_strains": [{"family": f, "organism": o, "clade_II": c2} for f, o, c2 in clade2_only],
        "motif_conservation": motif_stats,
        "c_tail_stats": {
            "Clade_I": {"len_mean": round(sum(ct1)/len(ct1), 2), "len_range": [min(ct1), max(ct1)], "charge_mean": round(sum(cq1)/len(cq1), 2), "charge_range": [min(cq1), max(cq1)]},
            "Clade_II": {"len_mean": round(sum(ct2)/len(ct2), 2), "len_range": [min(ct2), max(ct2)], "charge_mean": round(sum(cq2)/len(cq2), 2), "charge_range": [min(cq2), max(cq2)]},
        },
        "paired_strains": paired_strains,
    }
    json_path = os.path.join(BASE_DIR, "pan_mucorales_audit_summary.json")
    with open(json_path, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
    print(f"\nSaved:\n  {csv_all_path}\n  {csv_pairs_path}\n  {json_path}")


if __name__ == "__main__":
    main()
