import json
import os
import math
import numpy as np

DATA_DIR = r"C:\Users\realm\.gemini\antigravity\brain\95d0e784-a977-49e4-9679-a3cd1f5ea3f2\scratch\data"

AA3TO1 = {
    'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G',
    'HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S',
    'THR':'T','TRP':'W','TYR':'Y','VAL':'V','MSE':'M'
}

# Standard BLOSUM62
BLOSUM62_ORDER = "ARNDCQEGHILKMFPSTWYV"
BLOSUM62_ROWS = [
    [ 4,-1,-2,-2, 0,-1,-1, 0,-2,-1,-1,-1,-1,-2,-1, 1, 0,-3,-2, 0],
    [-1, 5, 0,-2,-3, 1, 0,-2, 0,-3,-2, 2,-1,-3,-2,-1,-1,-3,-2,-3],
    [-2, 0, 6, 1,-3, 0, 0, 0, 1,-3,-3, 0,-2,-3,-2, 1, 0,-4,-2,-3],
    [-2,-2, 1, 6,-3, 0, 2,-1,-1,-3,-4,-1,-3,-3,-1, 0,-1,-4,-3,-3],
    [ 0,-3,-3,-3, 9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1],
    [-1, 1, 0, 0,-3, 5, 2,-2, 0,-3,-2, 1, 0,-3,-1, 0,-1,-2,-1,-2],
    [-1, 0, 0, 2,-4, 2, 5,-2, 0,-3,-3, 1,-2,-3,-1, 0,-1,-3,-2,-2],
    [ 0,-2, 0,-1,-3,-2,-2, 6,-2,-4,-4,-2,-3,-3,-2, 0,-2,-2,-3,-3],
    [-2, 0, 1,-1,-3, 0, 0,-2, 8,-3,-3,-1,-2,-1,-2,-1,-2,-2, 2,-3],
    [-1,-3,-3,-3,-1,-3,-3,-4,-3, 4, 2,-3, 1, 0,-3,-2,-1,-3,-1, 3],
    [-1,-2,-3,-4,-1,-2,-3,-4,-3, 2, 4,-2, 2, 0,-3,-2,-1,-2,-1, 1],
    [-1, 2, 0,-1,-3, 1, 1,-2,-1,-3,-2, 5,-1,-3,-1, 0,-1,-3,-2,-2],
    [-1,-1,-2,-3,-1, 0,-2,-3,-2, 1, 2,-1, 5, 0,-2,-1,-1,-1,-1, 1],
    [-2,-3,-3,-3,-2,-3,-3,-3,-1, 0, 0,-3, 0, 6,-4,-2,-2, 1, 3,-1],
    [-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4, 7,-1,-1,-4,-3,-2],
    [ 1,-1, 1, 0,-1, 0, 0, 0,-1,-2,-2, 0,-1,-2,-1, 4, 1,-3,-2,-2],
    [ 0,-1, 0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1, 1, 5,-2,-2, 0],
    [-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1, 1,-4,-3,-2,11, 2,-3],
    [-2,-2,-2,-3,-2,-1,-2,-3, 2,-1,-1,-2,-1, 3,-3,-2,-2, 2, 7,-1],
    [ 0,-3,-3,-3,-1,-2,-2,-3,-3, 3, 1,-2, 1,-1,-2,-2, 0,-3,-1, 4],
]
B62 = {}
for i, a in enumerate(BLOSUM62_ORDER):
    for j, b in enumerate(BLOSUM62_ORDER):
        B62[(a, b)] = BLOSUM62_ROWS[i][j]

def score_aa(a, b):
    return B62.get((a, b), -1)

def nw_affine(s1, s2, gap_open=-11, gap_ext=-1):
    # Global Needleman-Wunsch with affine gap penalty (Gotoh)
    m, n = len(s1), len(s2)
    NEG = -10**9
    M = [[NEG]*(n+1) for _ in range(m+1)]
    X = [[NEG]*(n+1) for _ in range(m+1)] # gap in s2 (vertical)
    Y = [[NEG]*(n+1) for _ in range(m+1)] # gap in s1 (horizontal)
    tM = [[0]*(n+1) for _ in range(m+1)]
    tX = [[0]*(n+1) for _ in range(m+1)]
    tY = [[0]*(n+1) for _ in range(m+1)]
    M[0][0] = 0
    for i in range(1, m+1):
        X[i][0] = gap_open + (i-1)*gap_ext
        tX[i][0] = 1
    for j in range(1, n+1):
        Y[0][j] = gap_open + (j-1)*gap_ext
        tY[0][j] = 2
    for i in range(1, m+1):
        a = s1[i-1]
        for j in range(1, n+1):
            b = s2[j-1]
            sc = score_aa(a, b)
            # M
            vals = (M[i-1][j-1], X[i-1][j-1], Y[i-1][j-1])
            best = max(vals)
            M[i][j] = best + sc
            tM[i][j] = vals.index(best)
            # X (s1[i-1] aligned to '-')
            v1 = M[i-1][j] + gap_open
            v2 = X[i-1][j] + gap_ext
            if v1 >= v2:
                X[i][j] = v1; tX[i][j] = 0
            else:
                X[i][j] = v2; tX[i][j] = 1
            # Y ('-' aligned to s2[j-1])
            v1 = M[i][j-1] + gap_open
            v2 = Y[i][j-1] + gap_ext
            if v1 >= v2:
                Y[i][j] = v1; tY[i][j] = 0
            else:
                Y[i][j] = v2; tY[i][j] = 2
    end_vals = (M[m][n], X[m][n], Y[m][n])
    state = end_vals.index(max(end_vals))
    a1, a2 = [], []
    i, j = m, n
    while i > 0 or j > 0:
        if state == 0:
            prev = tM[i][j]
            a1.append(s1[i-1]); a2.append(s2[j-1])
            i -= 1; j -= 1
            state = prev
        elif state == 1:
            prev = tX[i][j]
            a1.append(s1[i-1]); a2.append('-')
            i -= 1
            state = prev
        else:
            prev = tY[i][j]
            a1.append('-'); a2.append(s2[j-1])
            j -= 1
            state = prev
    return "".join(reversed(a1)), "".join(reversed(a2)), max(end_vals)

def profile_align(prof1, prof2, gap_open=-11, gap_ext=-1):
    # prof1: list of aligned strings (all same len m), prof2: list of aligned strings (all same len n)
    m, n = len(prof1[0]), len(prof2[0])
    def col_score(ci, cj):
        tot = 0.0
        cnt = 0
        for s1 in prof1:
            a = s1[ci]
            for s2 in prof2:
                b = s2[cj]
                if a != '-' and b != '-':
                    tot += score_aa(a, b)
                elif a != '-' or b != '-':
                    tot += -2.0
                cnt += 1
        return tot / cnt
    NEG = -1e9
    M = [[NEG]*(n+1) for _ in range(m+1)]
    X = [[NEG]*(n+1) for _ in range(m+1)]
    Y = [[NEG]*(n+1) for _ in range(m+1)]
    tM = [[0]*(n+1) for _ in range(m+1)]
    tX = [[0]*(n+1) for _ in range(m+1)]
    tY = [[0]*(n+1) for _ in range(m+1)]
    M[0][0] = 0.0
    for i in range(1, m+1):
        X[i][0] = gap_open + (i-1)*gap_ext
        tX[i][0] = 1
    for j in range(1, n+1):
        Y[0][j] = gap_open + (j-1)*gap_ext
        tY[0][j] = 2
    for i in range(1, m+1):
        for j in range(1, n+1):
            sc = col_score(i-1, j-1)
            vals = (M[i-1][j-1], X[i-1][j-1], Y[i-1][j-1])
            best = max(vals)
            M[i][j] = best + sc
            tM[i][j] = vals.index(best)
            v1, v2 = M[i-1][j] + gap_open, X[i-1][j] + gap_ext
            if v1 >= v2: X[i][j] = v1; tX[i][j] = 0
            else: X[i][j] = v2; tX[i][j] = 1
            v1, v2 = M[i][j-1] + gap_open, Y[i][j-1] + gap_ext
            if v1 >= v2: Y[i][j] = v1; tY[i][j] = 0
            else: Y[i][j] = v2; tY[i][j] = 2
    end_vals = (M[m][n], X[m][n], Y[m][n])
    state = end_vals.index(max(end_vals))
    cols1, cols2 = [[] for _ in prof1], [[] for _ in prof2]
    i, j = m, n
    while i > 0 or j > 0:
        if state == 0:
            prev = tM[i][j]
            for k, s in enumerate(prof1): cols1[k].append(s[i-1])
            for k, s in enumerate(prof2): cols2[k].append(s[j-1])
            i -= 1; j -= 1; state = prev
        elif state == 1:
            prev = tX[i][j]
            for k, s in enumerate(prof1): cols1[k].append(s[i-1])
            for k in range(len(prof2)): cols2[k].append('-')
            i -= 1; state = prev
        else:
            prev = tY[i][j]
            for k in range(len(prof1)): cols1[k].append('-')
            for k, s in enumerate(prof2): cols2[k].append(s[j-1])
            j -= 1; state = prev
    return ["".join(reversed(c)) for c in cols1] + ["".join(reversed(c)) for c in cols2]

def progressive_msa(named_seqs):
    # UPGMA guide tree from pairwise percent identity
    names = [x[0] for x in named_seqs]
    seqs = [x[1] for x in named_seqs]
    n = len(names)
    dist = {}
    id_mat = np.zeros((n, n))
    for i in range(n):
        id_mat[i, i] = 100.0
        for j in range(i+1, n):
            a1, a2, _ = nw_affine(seqs[i], seqs[j])
            matches = sum(1 for x, y in zip(a1, a2) if x == y and x != '-')
            aligned = sum(1 for x, y in zip(a1, a2) if x != '-' and y != '-')
            pid = 100.0 * matches / max(aligned, 1)
            id_mat[i, j] = id_mat[j, i] = pid
            dist[(i, j)] = 100.0 - pid
    clusters = {i: ([names[i]], [seqs[i]]) for i in range(n)}
    next_id = n
    while len(clusters) > 1:
        keys = sorted(clusters.keys())
        best_pair = None
        best_d = 1e9
        for idx1 in range(len(keys)):
            for idx2 in range(idx1+1, len(keys)):
                k1, k2 = keys[idx1], keys[idx2]
                d = dist.get((k1, k2), dist.get((k2, k1), 50.0))
                if d < best_d:
                    best_d = d
                    best_pair = (k1, k2)
        k1, k2 = best_pair
        n1, p1 = clusters.pop(k1)
        n2, p2 = clusters.pop(k2)
        merged_p = profile_align(p1, p2)
        merged_n = n1 + n2
        for ok in list(clusters.keys()):
            d1 = dist.get((k1, ok), dist.get((ok, k1), 50.0))
            d2 = dist.get((k2, ok), dist.get((ok, k2), 50.0))
            dist[(next_id, ok)] = (d1*len(n1) + d2*len(n2)) / (len(n1)+len(n2))
        clusters[next_id] = (merged_n, merged_p)
        next_id += 1
    final_names, final_aln = list(clusters.values())[0]
    order_map = dict(zip(final_names, final_aln))
    return [(nm, order_map[nm]) for nm in names], id_mat

def load_fasta_seq(acc):
    p = os.path.join(DATA_DIR, f"{acc}.json")
    with open(p, encoding="utf-8") as f:
        d = json.load(f)
    return d["sequence"]["value"]

# Load core sequences
core_defs = [
    ("HuHF_P02794", "P02794"),
    ("HuLF_P02792", "P02792"),
    ("HoLF_P02791", "P02791"),
    ("CeFTN2_Q9TYS3", "Q9TYS3"),
    ("CeFTN1_O16453", "O16453"),
    ("Pblak_A0A162U993", "A0A162U993"),
    ("Rdele_I1CM63", "I1CM63"),
]

# Also check if Rhizopus paralog RO3G_08744 or Phycomyces paralogs exist
extra_defs = []
for fn in ["phycomyces_ferritins.json", "rhizopus_ferritins.json"]:
    fp = os.path.join(DATA_DIR, fn)
    if os.path.exists(fp):
        with open(fp, encoding="utf-8") as f:
            res = json.load(f).get("results", [])
        print(f"\n=== PARALOG CHECK: {fn} ({len(res)} hits) ===")
        for h in res:
            acc = h["primaryAccession"]
            org = h["organism"]["scientificName"]
            seq = h["sequence"]["value"]
            genes = [g.get("geneName", {}).get("value", "") or (g.get("orderedLocusNames", [{}])[0].get("value", "") if g.get("orderedLocusNames") else "") or (g.get("orfNames", [{}])[0].get("value", "") if g.get("orfNames") else "") for g in h.get("genes", [])]
            print(f"  {acc:12s} | len={len(seq):3d} | {org:35s} | {genes}")

core_seqs = []
for label, acc in core_defs:
    if os.path.exists(os.path.join(DATA_DIR, f"{acc}.json")):
        core_seqs.append((label, load_fasta_seq(acc)))

msa, id_mat = progressive_msa(core_seqs)

print("\n=== PAIRWISE SEQUENCE IDENTITY (%) (Core Eukaryotic Set) ===")
labels = [x[0] for x in core_seqs]
header = f"{'':18s}" + "".join(f"{lb[:12]:>13s}" for lb in labels)
print(header)
for i, lb in enumerate(labels):
    row = f"{lb:18s}" + "".join(f"{id_mat[i,j]:13.1f}" for j in range(len(labels)))
    print(row)

print("\n=== CORE EUKARYOTIC MSA (BLOSUM62 Progressive) ===")
aln_len = len(msa[0][1])
# Track residue numbers for each sequence
pos_maps = {} # label -> list of 1-based UniProt resnum (or None for gap) per column
for lb, aln in msa:
    c = 0
    pm = []
    for ch in aln:
        if ch != '-':
            c += 1
            pm.append(c)
        else:
            pm.append(None)
    pos_maps[lb] = pm

block = 80
for start in range(0, aln_len, block):
    end = min(start + block, aln_len)
    print(f"\nCols {start+1}-{end}:")
    for lb, aln in msa:
        seg = aln[start:end]
        nums = [pos_maps[lb][k] for k in range(start, end) if pos_maps[lb][k] is not None]
        rng = f"{nums[0]:3d}-{nums[-1]:3d}" if nums else "  -   "
        print(f"{lb:18s} {rng}  {seg}")
    # conservation line
    cons = []
    for k in range(start, end):
        col = [aln[k] for _, aln in msa]
        if len(set(col)) == 1 and col[0] != '-':
            cons.append('*')
        elif '-' not in col and all(score_aa(col[0], c) > 0 for c in col[1:]):
            cons.append(':')
        else:
            cons.append(' ')
    print(f"{'Conservation':18s} {'':7s}  {''.join(cons)}")

# Print full column-by-column key alignment mapping anchored on CeFTN2_Q9TYS3 and HuHF_P02794
def get_col_by_res(label, resnum):
    pm = pos_maps[label]
    for idx, r in enumerate(pm):
        if r == resnum:
            return idx
    return None

def describe_col(col_idx, tag):
    parts = []
    for lb, aln in msa:
        aa = aln[col_idx]
        rn = pos_maps[lb][col_idx]
        parts.append(f"{lb.split('_')[0]}:{aa}{rn if rn else '-'}")
    print(f"  Col {col_idx+1:3d} [{tag:26s}] -> " + " | ".join(parts))

print("\n=== KEY RESIDUE MAPPING (UniProt 1-based numbering, incl. Met1) ===")
print("-- Ferroxidase Center & 2nd Sphere (anchored on CeFTN2_Q9TYS3 UniProt numbering) --")
# Check exact CeFTN2 UniProt numbering vs 7URH PDB numbering first!
ftn2_seq = dict(core_seqs)["CeFTN2_Q9TYS3"]
huhf_seq = dict(core_seqs)["HuHF_P02794"]
print("Verify CeFTN2 UniProt around FOC:")
for r in [23, 24, 29, 30, 58, 59, 61, 62, 103, 104, 106, 107, 137, 138]:
    print(f"  Q9TYS3 UniProt {r} = {ftn2_seq[r-1]}")

# Now do 3D STRUCTURAL ANALYSIS & SUPERPOSITION!
def parse_pdb_full(path, chain_pref=None):
    atoms_by_chain = {}
    biomt = {}
    hets = []
    with open(path, encoding="utf-8", errors="ignore") as f:
        for line in f:
            if line.startswith("REMARK 350   BIOMT"):
                row = int(line[18])
                mat_id = int(line[19:23])
                vals = [float(line[23:33]), float(line[33:43]), float(line[43:53]), float(line[53:68])]
                biomt.setdefault(mat_id, [None, None, None])[row-1] = vals
            elif line.startswith("ATOM  "):
                alt = line[16]
                if alt not in (' ', 'A'): continue
                aname = line[12:16].strip()
                resname = line[17:20].strip()
                ch = line[21]
                resseq = int(line[22:26])
                icode = line[26].strip()
                if icode: continue
                xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
                bfac = float(line[60:66])
                atoms_by_chain.setdefault(ch, {}).setdefault((resseq, AA3TO1.get(resname, 'X')), []).append((aname, xyz, bfac))
            elif line.startswith("HETATM"):
                resname = line[17:20].strip()
                if resname in ("FE", "FE2", "MG", "CD", "ZN", "MN", "CA"):
                    aname = line[12:16].strip()
                    ch = line[21]
                    resseq = int(line[22:26])
                    xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
                    hets.append((resname, ch, resseq, xyz))
    ch = chain_pref if (chain_pref and chain_pref in atoms_by_chain) else sorted(atoms_by_chain.keys())[0]
    return atoms_by_chain[ch], atoms_by_chain, biomt, hets

def kabsch(P, Q):
    # Find R, t minimizing || (P @ R.T + t) - Q ||
    cP = P.mean(axis=0)
    cQ = Q.mean(axis=0)
    P0 = P - cP
    Q0 = Q - cQ
    H = P0.T @ Q0
    U, S, Vt = np.linalg.svd(H)
    d = np.linalg.det(Vt.T @ U.T)
    D = np.diag([1.0, 1.0, 1.0 if d >= 0 else -1.0])
    R = Vt.T @ D @ U.T
    t = cQ - cP @ R.T
    diff = (P @ R.T + t) - Q
    rmsd = math.sqrt(np.mean(np.sum(diff**2, axis=1)))
    return R, t, rmsd

def map_pdb_to_uniprot(pdb_res_dict, up_seq):
    # Align PDB chain sequence to UniProt sequence to get exact pdb_resseq <-> uniprot_1based mapping
    items = sorted(pdb_res_dict.keys(), key=lambda x: x[0])
    pdb_seq = "".join(x[1] for x in items)
    a1, a2, _ = nw_affine(pdb_seq, up_seq)
    mapping = {} # uniprot_1based -> (pdb_resseq, aa)
    rev_map = {} # pdb_resseq -> uniprot_1based
    i = j = 0
    for c1, c2 in zip(a1, a2):
        if c1 != '-' and c2 != '-':
            mapping[j+1] = items[i]
            rev_map[items[i][0]] = j+1
        if c1 != '-': i += 1
        if c2 != '-': j += 1
    return mapping, rev_map

def get_ca(res_dict, key):
    for aname, xyz, bfac in res_dict[key]:
        if aname == "CA":
            return xyz, bfac
    return None, None

structs = {}
struct_specs = [
    ("HuHF_P02794", "4ZJK.pdb", "A"),
    ("HuLF_P02792", "2FFX.pdb", "J"),
    ("HoLF_P02791", "1IER.pdb", "A"),
    ("CeFTN2_Q9TYS3", "7URH.pdb", "A"),
    ("CeFTN1_O16453", "AF_O16453.pdb", "A"),
    ("Pblak_A0A162U993", "AF_A0A162U993.pdb", "A"),
    ("Rdele_I1CM63", "AF_I1CM63.pdb", "A"),
]

seq_dict = dict(core_seqs)
for lb, fn, ch in struct_specs:
    fp = os.path.join(DATA_DIR, fn)
    if not os.path.exists(fp): continue
    rd, all_ch, biomt, hets = parse_pdb_full(fp, ch)
    up2pdb, pdb2up = map_pdb_to_uniprot(rd, seq_dict[lb])
    structs[lb] = {"res": rd, "all_ch": all_ch, "biomt": biomt, "hets": hets, "up2pdb": up2pdb, "pdb2up": pdb2up}

print("\n=== VERIFY 7URH & 4ZJK NUMBERING VS UNIPROT ===")
for lb in ["CeFTN2_Q9TYS3", "HuHF_P02794", "HuLF_P02792", "HoLF_P02791"]:
    up2pdb = structs[lb]["up2pdb"]
    sample = [(u, up2pdb[u][0], up2pdb[u][1]) for u in sorted(up2pdb.keys())[:5]]
    offset_set = set(u - up2pdb[u][0] for u in up2pdb)
    print(f"  {lb:16s}: UniProt - PDB offset = {offset_set}, first 5 = {sample}")

# Superimpose all structures onto CeFTN2 (7URH chain A) AND onto HuHF (4ZJK chain A)
ref_lb = "CeFTN2_Q9TYS3"
ref_s = structs[ref_lb]
print(f"\n=== 3D SUPERPOSITION ONTO {ref_lb} (7URH Chain A) ===")
sup_to_7urh = {ref_lb: (np.eye(3), np.zeros(3))}
for lb in structs:
    if lb == ref_lb: continue
    # Build paired CA list from MSA
    P, Q = [], []
    for col in range(aln_len):
        u_ref = pos_maps[ref_lb][col]
        u_mob = pos_maps[lb][col]
        if u_ref and u_mob and u_ref in ref_s["up2pdb"] and u_mob in structs[lb]["up2pdb"]:
            ca_ref, _ = get_ca(ref_s["res"], ref_s["up2pdb"][u_ref])
            ca_mob, _ = get_ca(structs[lb]["res"], structs[lb]["up2pdb"][u_mob])
            if ca_ref is not None and ca_mob is not None:
                P.append(ca_mob); Q.append(ca_ref)
    P, Q = np.array(P), np.array(Q)
    R, t, rmsd = kabsch(P, Q)
    # Iterative core RMSD (exclude disordered tails >3.5A)
    dists = np.linalg.norm((P @ R.T + t) - Q, axis=1)
    mask = dists < 3.5
    R, t, rmsd_core = kabsch(P[mask], Q[mask])
    sup_to_7urh[lb] = (R, t)
    print(f"  {lb:18s} vs 7URH: {len(P)} aligned CAs (full RMSD={rmsd:.2f} A), core {mask.sum()} CAs RMSD={rmsd_core:.2f} A")

# Inspect 7URH metal sites (FE) and EVERY residue within 6.5 A of FE
print("\n=== 7URH (CeFTN2) EXPERIMENTAL Fe ACTIVE SITE AUDIT ===")
ftn2_hets = [h for h in ref_s["hets"] if h[1] == "A" and h[0] in ("FE", "FE2")]
for h in ftn2_hets:
    resname, ch, rnum, fxyz = h
    print(f"Metal {resname} {ch}:{rnum} at {np.round(fxyz, 2)}")
    near = []
    for (pr, aa), atoms in ref_s["res"].items():
        dmin = min(np.linalg.norm(xyz - fxyz) for _, xyz, _ in atoms)
        if dmin < 7.0:
            up_r = ref_s["pdb2up"].get(pr, None)
            near.append((dmin, pr, up_r, aa))
    near.sort()
    for dmin, pr, up_r, aa in near:
        col = get_col_by_res(ref_lb, up_r) if up_r else None
        # Check equivalent residues in all aligned proteins + 3D CA distance after superposition!
        ca_ref, _ = get_ca(ref_s["res"], (pr, aa))
        eqs = []
        for lb in ["HuHF_P02794", "HuLF_P02792", "HoLF_P02791", "CeFTN1_O16453", "Pblak_A0A162U993", "Rdele_I1CM63"]:
            if col is None: continue
            u_m = pos_maps[lb][col]
            aa_m = dict(msa)[lb][col]
            ca_d = ""
            plddt_s = ""
            if u_m and lb in structs and u_m in structs[lb]["up2pdb"]:
                ca_m, bf = get_ca(structs[lb]["res"], structs[lb]["up2pdb"][u_m])
                if ca_m is not None:
                    R, t = sup_to_7urh[lb]
                    d_ca = np.linalg.norm((ca_m @ R.T + t) - ca_ref)
                    ca_d = f"({d_ca:.2f}A"
                    if lb.startswith(("Pblak", "Rdele", "CeFTN1")):
                        ca_d += f",pLDDT={bf:.0f})"
                    else:
                        ca_d += ")"
            eqs.append(f"{lb.split('_')[0]}:{aa_m}{u_m if u_m else '-'}{ca_d}")
        print(f"  d={dmin:4.2f}A | 7URH PDB={aa}{pr:3d} (UP={up_r:3d}) | " + " ; ".join(eqs))

# Also inspect 4ZJK (HuHF) metal sites
print("\n=== 4ZJK (HuHF) EXPERIMENTAL Fe/Mg SITES (FOC + 3-fold channel!) ===")
huhf_s = structs["HuHF_P02794"]
for h in sorted(huhf_s["hets"], key=lambda x: (x[0], x[2])):
    resname, ch, rnum, fxyz = h
    near = []
    for (pr, aa), atoms in huhf_s["res"].items():
        dmin = min(np.linalg.norm(xyz - fxyz) for _, xyz, _ in atoms)
        if dmin < 5.5:
            up_r = huhf_s["pdb2up"].get(pr, None)
            near.append((dmin, pr, up_r, aa))
    near.sort()
    s_near = ", ".join(f"{aa}{pr}(UP{up_r}):{d:.2f}A" for d, pr, up_r, aa in near[:6])
    print(f"  4ZJK {resname:3s} {ch}:{rnum:3d} -> {s_near}")

# Build 24-mer biological assembly of 4ZJK (HuHF) to get EXACT 3-fold and 4-fold axes!
print("\n=== 24-MER SYMMETRY & 3-FOLD / 4-FOLD CHANNEL RESIDUE AUDIT (Anchored on 4ZJK 24-mer) ===")
biomt_4zjk = huhf_s["biomt"]
# Extract all CA coords of chain A in 4ZJK
ca_4zjk = np.array([get_ca(huhf_s["res"], k)[0] for k in sorted(huhf_s["res"].keys())])
# Apply 24 BIOMT transforms
all_sub_centers = []
mats_4zjk = []
for mid in sorted(biomt_4zjk.keys()):
    M = np.array(biomt_4zjk[mid])
    R, t = M[:, :3], M[:, 3]
    mats_4zjk.append((mid, R, t))
    sub_ca = ca_4zjk @ R.T + t
    all_sub_centers.append(sub_ca.mean(axis=0))
cage_center = np.mean(all_sub_centers, axis=0)
print(f"4ZJK 24-mer cage center: {np.round(cage_center, 3)}, n_subunits={len(mats_4zjk)}")

# Identify 3-fold and 4-fold rotation axes from BIOMT matrices!
axes_3fold = []
axes_4fold = []
for mid, R, t in mats_4zjk:
    tr = np.trace(R)
    angle = math.degrees(math.acos(max(-1.0, min(1.0, (tr - 1.0) / 2.0))))
    if abs(angle - 120.0) < 1.0 or abs(angle - 90.0) < 1.0:
        eigvals, eigvecs = np.linalg.eig(R)
        idx = np.argmin(np.abs(eigvals - 1.0))
        v = np.real(eigvecs[:, idx])
        v = v / np.linalg.norm(v)
        # Check sign so it points toward chain A
        cA = ca_4zjk.mean(axis=0) - cage_center
        if np.dot(v, cA) < 0:
            v = -v
        if abs(angle - 120.0) < 1.0:
            axes_3fold.append((mid, v))
        else:
            axes_4fold.append((mid, v))

# Deduplicate axes and find the 3-fold axis closest to chain A (the one chain A participates in!)
def dedup_axes(ax_list):
    uniq = []
    for mid, v in ax_list:
        if not any(abs(np.dot(v, u)) > 0.999 for _, u in uniq):
            uniq.append((mid, v))
    return uniq

u3 = dedup_axes(axes_3fold)
u4 = dedup_axes(axes_4fold)
# Find which 3-fold axis (both +v and -v rays) comes closest to chain A atoms
best_3_ray = None
best_3_d = 1e9
for _, v in u3:
    for sgn in (1.0, -1.0):
        ray = sgn * v
        # distance of chain A CAs to this ray from cage_center
        rel = ca_4zjk - cage_center
        proj = rel @ ray
        pos_mask = proj > 0
        if pos_mask.any():
            perp = np.linalg.norm(rel[pos_mask] - np.outer(proj[pos_mask], ray), axis=1)
            dmin = perp.min()
            if dmin < best_3_d:
                best_3_d = dmin
                best_3_ray = ray

best_4_ray = None
best_4_d = 1e9
for _, v in u4:
    for sgn in (1.0, -1.0):
        ray = sgn * v
        rel = ca_4zjk - cage_center
        proj = rel @ ray
        pos_mask = proj > 0
        if pos_mask.any():
            perp = np.linalg.norm(rel[pos_mask] - np.outer(proj[pos_mask], ray), axis=1)
            dmin = perp.min()
            if dmin < best_4_d:
                best_4_d = dmin
                best_4_ray = ray

print(f"Closest 3-fold ray to 4ZJK chain A: {np.round(best_3_ray, 4)} (min CA dist to axis = {best_3_d:.2f} A)")
print(f"Closest 4-fold ray to 4ZJK chain A: {np.round(best_4_ray, 4)} (min CA dist to axis = {best_4_d:.2f} A)")

# Superimpose ALL structures onto 4ZJK chain A so we can measure EVERY residue's exact radial position & distance to 3-fold & 4-fold axes!
sup_to_4zjk = {"HuHF_P02794": (np.eye(3), np.zeros(3))}
for lb in structs:
    if lb == "HuHF_P02794": continue
    P, Q = [], []
    for col in range(aln_len):
        u_ref = pos_maps["HuHF_P02794"][col]
        u_mob = pos_maps[lb][col]
        if u_ref and u_mob and u_ref in huhf_s["up2pdb"] and u_mob in structs[lb]["up2pdb"]:
            ca_ref, _ = get_ca(huhf_s["res"], huhf_s["up2pdb"][u_ref])
            ca_mob, _ = get_ca(structs[lb]["res"], structs[lb]["up2pdb"][u_mob])
            if ca_ref is not None and ca_mob is not None:
                P.append(ca_mob); Q.append(ca_ref)
    P, Q = np.array(P), np.array(Q)
    R, t, _ = kabsch(P, Q)
    dists = np.linalg.norm((P @ R.T + t) - Q, axis=1)
    mask = dists < 3.5
    R, t, rmsd_core = kabsch(P[mask], Q[mask])
    sup_to_4zjk[lb] = (R, t)
    print(f"  {lb:18s} vs 4ZJK: core {mask.sum()} CAs RMSD={rmsd_core:.2f} A")

def audit_channel(ray, name, cutoff_heavy=8.5):
    print(f"\n=== {name} CHANNEL LINING RESIDUES (Outer -> Inner by axial z from cage center) ===")
    # Find all columns where HuHF has any heavy atom within cutoff_heavy of the ray
    channel_cols = []
    for col in range(aln_len):
        u_ref = pos_maps["HuHF_P02794"][col]
        if not u_ref or u_ref not in huhf_s["up2pdb"]: continue
        key = huhf_s["up2pdb"][u_ref]
        atoms = huhf_s["res"][key]
        ca_xyz, _ = get_ca(huhf_s["res"], key)
        rel_ca = ca_xyz - cage_center
        z_ca = float(np.dot(rel_ca, ray))
        r_ca = float(np.linalg.norm(rel_ca - z_ca * ray))
        min_r = 1e9
        min_z = z_ca
        min_aname = ""
        for aname, xyz, _ in atoms:
            rel = xyz - cage_center
            z = float(np.dot(rel, ray))
            r = float(np.linalg.norm(rel - z * ray))
            if r < min_r:
                min_r = r; min_z = z; min_aname = aname
        if z_ca > 30.0 and min_r < cutoff_heavy:
            channel_cols.append((min_z, min_r, r_ca, min_aname, col))
    channel_cols.sort(reverse=True) # outer (high z ~62A) to inner (low z ~38A)
    for min_z, min_r, r_ca, min_aname, col in channel_cols:
        # Also compute min heavy atom radial dist for Pblak and Rdele and CeFTN2!
        entries = []
        for lb in ["HuHF_P02794", "HuLF_P02792", "HoLF_P02791", "CeFTN2_Q9TYS3", "CeFTN1_O16453", "Pblak_A0A162U993", "Rdele_I1CM63"]:
            u = pos_maps[lb][col]
            aa = dict(msa)[lb][col]
            extra = ""
            if u and lb in structs and u in structs[lb]["up2pdb"]:
                R, t = sup_to_4zjk[lb]
                atoms = structs[lb]["res"][structs[lb]["up2pdb"][u]]
                mr = min(float(np.linalg.norm(((xyz @ R.T + t) - cage_center) - np.dot((xyz @ R.T + t) - cage_center, ray)*ray)) for _, xyz, _ in atoms)
                extra = f"(r={mr:.1f})"
            entries.append(f"{lb.split('_')[0]}:{aa}{u if u else '-'}{extra}")
        print(f"  z={min_z:5.1f}A r_min={min_r:4.1f}A(CA:{r_ca:4.1f}) [{min_aname:3s}] Col{col+1:3d} | " + " | ".join(entries))

audit_channel(best_3_ray, "3-FOLD", cutoff_heavy=8.5)
audit_channel(best_4_ray, "4-FOLD", cutoff_heavy=7.0)
