import json
import os
import math
import random
import numpy as np
import sys

SCRATCH = r"C:\Users\realm\.gemini\antigravity\brain\95d0e784-a977-49e4-9679-a3cd1f5ea3f2\scratch"
DATA_DIR = os.path.join(SCRATCH, "data")
OUT_DIR = os.path.join(SCRATCH, "deliverables")
os.makedirs(OUT_DIR, exist_ok=True)
sys.path.insert(0, SCRATCH)

from full_msa_and_3d_audit import (
    nw_affine, progressive_msa, load_fasta_seq, parse_pdb_full,
    map_pdb_to_uniprot, kabsch, get_ca
)

# =========================================================
# 1. BUILD 22-SEQUENCE CROSS-KINGDOM + MUCORALES MSA & NJ TREE (100 BOOTSTRAPS)
# =========================================================
# Load Mucorales json maps
muc_seqs = {}
for fn in ["phycomyces_ferritins.json", "rhizopus_ferritins.json", "mucorales_ferritins.json"]:
    with open(os.path.join(DATA_DIR, fn), encoding="utf-8") as f:
        for h in json.load(f).get("results", []):
            muc_seqs[h["primaryAccession"]] = h["sequence"]["value"]

tree_taxa = [
    # Vertebrate H & L
    ("HuHF_P02794",       load_fasta_seq("P02794")),
    ("HuLF_P02792",       load_fasta_seq("P02792")),
    ("HoLF_P02791",       load_fasta_seq("P02791")),
    # Nematode
    ("CeFTN2_Q9TYS3",     load_fasta_seq("Q9TYS3")),
    ("CeFTN1_O16453",     load_fasta_seq("O16453")),
    # Mucorales Clade I (Canonical H-like)
    ("Pblak_A0A162U993",  load_fasta_seq("A0A162U993")),
    ("Rdele_I1CM63",      load_fasta_seq("I1CM63")),
    ("Rdele_I1C6F9",      muc_seqs["I1C6F9"]),
    ("Rmicr_A0A2G4SSQ9",  muc_seqs["A0A2G4SSQ9"]),
    ("Rstol_A0A367IU06",  muc_seqs["A0A367IU06"]),
    ("Mcirc_S2KFA4",      muc_seqs["S2KFA4"]),
    ("Lcory_A0A068SE08",  muc_seqs["A0A068SE08"]),
    ("Aglau_A0A168Q177",  muc_seqs["A0A168Q177"]),
    ("Aossi_A0A8H7BQT7",  muc_seqs["A0A8H7BQT7"]),
    ("Srace_A0A1X2HDK2",  muc_seqs["A0A1X2HDK2"]),
    # Mucorales Clade II (L-like / 3-fold charge-inverted)
    ("Rmicr_A0A2G4T6L1",  muc_seqs["A0A2G4T6L1"]),
    ("Mcirc_S2J7C4",      muc_seqs["S2J7C4"]),
    ("Lcory_A0A068S5M1",  muc_seqs["A0A068S5M1"]),
    ("Aossi_A0A8H7EL92",  muc_seqs["A0A8H7EL92"]),
    ("Srace_A0A1X2HJA9",  muc_seqs["A0A1X2HJA9"]),
    # Divergent Phycomyces paralog
    ("Pblak_A0ABR3B3D5",  muc_seqs["A0ABR3B3D5"]),
    # Bacterial outgroups
    ("EcFtnA_P0A998",     load_fasta_seq("P0A998")),
    ("EcBfr_P0ABD3",      load_fasta_seq("P0ABD3")),
]

msa_all, id_all = progressive_msa(tree_taxa)

# Save full aligned FASTA & core 7-sequence aligned FASTA
with open(os.path.join(OUT_DIR, "ferritin_cross_kingdom_23seq_msa.fasta"), "w", encoding="utf-8") as f:
    for lb, aln in msa_all:
        f.write(f">{lb}\n{aln}\n")

core_labels = ["HuHF_P02794", "HuLF_P02792", "HoLF_P02791", "CeFTN2_Q9TYS3", "CeFTN1_O16453", "Pblak_A0A162U993", "Rdele_I1CM63"]
msa_core, _ = progressive_msa([(lb, seq) for lb, seq in tree_taxa if lb in core_labels])
with open(os.path.join(OUT_DIR, "ferritin_core_7seq_msa.fasta"), "w", encoding="utf-8") as f:
    for lb, aln in msa_core:
        f.write(f">{lb}\n{aln}\n")

# Kimura protein distance + Neighbor-Joining (Saitou & Nei 1987)
def kimura_dist(s1, s2, col_indices):
    diff = 0
    valid = 0
    for c in col_indices:
        a, b = s1[c], s2[c]
        if a != '-' and b != '-':
            valid += 1
            if a != b:
                diff += 1
    if valid == 0:
        return 3.0
    p = diff / valid
    if p >= 0.85:
        return 3.0
    val = 1.0 - p - 0.2 * p * p
    return -math.log(max(val, 1e-4))

def neighbor_joining(names, D):
    # Returns tree as nested tuples (left, dL, right, dR) and split sets
    n = len(names)
    active = {i: names[i] for i in range(n)}
    leaves = {i: frozenset([names[i]]) for i in range(n)}
    dmat = { (i, j): D[i, j] for i in range(n) for j in range(n) }
    next_id = n
    splits = []
    while len(active) > 2:
        keys = sorted(active.keys())
        m = len(keys)
        r = {k: sum(dmat[(k, ok)] for ok in keys if ok != k) for k in keys}
        best_q = 1e18
        best_pair = None
        for i_idx in range(m):
            for j_idx in range(i_idx+1, m):
                u, v = keys[i_idx], keys[j_idx]
                q = (m - 2) * dmat[(u, v)] - r[u] - r[v]
                if q < best_q:
                    best_q = q
                    best_pair = (u, v)
        u, v = best_pair
        duv = dmat[(u, v)]
        du = max(0.0, 0.5 * duv + (r[u] - r[v]) / (2.0 * (m - 2)))
        dv = max(0.0, duv - du)
        new_node = (active[u], du, active[v], dv)
        new_leafset = leaves[u] | leaves[v]
        splits.append(new_leafset)
        for ok in keys:
            if ok not in (u, v):
                d_new = max(0.0, 0.5 * (dmat[(u, ok)] + dmat[(v, ok)] - duv))
                dmat[(next_id, ok)] = dmat[(ok, next_id)] = d_new
        dmat[(next_id, next_id)] = 0.0
        del active[u]; del active[v]
        active[next_id] = new_node
        leaves[next_id] = new_leafset
        next_id += 1
    k1, k2 = sorted(active.keys())
    d12 = max(0.0, dmat[(k1, k2)])
    tree = (active[k1], d12 / 2.0, active[k2], d12 / 2.0)
    return tree, splits

def get_splits_unrooted(tree, all_names):
    all_set = frozenset(all_names)
    out = set()
    def rec(node):
        if isinstance(node, str):
            return frozenset([node])
        l, dl, r, dr = node
        sl = rec(l)
        sr = rec(r)
        s = sl | sr
        if 1 < len(s) < len(all_set) - 1:
            canon = min(s, all_set - s, key=lambda x: (len(x), sorted(x)))
            out.add(canon)
        return s
    rec(tree)
    return out

# Compute observed distance matrix & NJ tree (filter columns with <50% gaps)
L = len(msa_all[0][1])
good_cols = [c for c in range(L) if sum(1 for _, s in msa_all if s[c] != '-') >= len(msa_all) * 0.5]
names = [lb for lb, _ in msa_all]
alns = [s for _, s in msa_all]
N = len(names)
D_obs = np.zeros((N, N))
for i in range(N):
    for j in range(i+1, N):
        D_obs[i, j] = D_obs[j, i] = kimura_dist(alns[i], alns[j], good_cols)

nj_tree, _ = neighbor_joining(names, D_obs)
obs_splits = get_splits_unrooted(nj_tree, names)

# 100 Bootstrap replicates
rng = random.Random(42)
boot_counts = {sp: 0 for sp in obs_splits}
N_BOOT = 100
for _ in range(N_BOOT):
    bcols = [rng.choice(good_cols) for _ in range(len(good_cols))]
    Db = np.zeros((N, N))
    for i in range(N):
        for j in range(i+1, N):
            Db[i, j] = Db[j, i] = kimura_dist(alns[i], alns[j], bcols)
    bt, _ = neighbor_joining(names, Db)
    bs = get_splits_unrooted(bt, names)
    for sp in obs_splits:
        if sp in bs:
            boot_counts[sp] += 1

# Re-root tree on bacterial outgroups (EcFtnA_P0A998 + EcBfr_P0ABD3) for clean Newick & ASCII output
# Convert unrooted binary tree to adjacency graph, root on edge separating bacteria from eukaryotes
adj = {}
def build_graph(node, parent=None, dist=0.0, nid=[0]):
    if isinstance(node, str):
        cur = node
    else:
        nid[0] += 1
        cur = f"IN{nid[0]}"
        l, dl, r, dr = node
        build_graph(l, cur, dl, nid)
        build_graph(r, cur, dr, nid)
    if parent is not None:
        adj.setdefault(cur, []).append((parent, dist))
        adj.setdefault(parent, []).append((cur, dist))
    return cur

build_graph(nj_tree)
outgroup = {"EcFtnA_P0A998", "EcBfr_P0ABD3"}

def leaves_under(u, blocked):
    res = set()
    stack = [u]
    seen = {blocked, u}
    while stack:
        cur = stack.pop()
        if cur in names:
            res.add(cur)
        for nb, _ in adj[cur]:
            if nb not in seen:
                seen.add(nb)
                stack.append(nb)
    return frozenset(res)

# Find edge that cleanly splits outgroup (or EcBfr_P0ABD3 if paraphyletic)
root_edge = None
for u in adj:
    for v, d in adj[u]:
        lu = leaves_under(u, v)
        if lu == frozenset(outgroup):
            root_edge = (u, v, d)
            break
    if root_edge: break
if not root_edge:
    # fallback: root at EcBfr_P0ABD3
    v, d = adj["EcBfr_P0ABD3"][0]
    root_edge = ("EcBfr_P0ABD3", v, d)

all_set = frozenset(names)
def to_newick(u, parent):
    if u in names:
        return u
    children = [(nb, d) for nb, d in adj[u] if nb != parent]
    parts = [f"{to_newick(nb, u)}:{d:.4f}" for nb, d in children]
    lu = leaves_under(u, parent)
    canon = min(lu, all_set - lu, key=lambda x: (len(x), sorted(x)))
    bs = boot_counts.get(canon, None)
    lbl = f"{bs}" if bs is not None else ""
    return f"({','.join(parts)}){lbl}"

u0, v0, d0 = root_edge
newick = f"({to_newick(u0, v0)}:{d0/2:.4f},{to_newick(v0, u0)}:{d0/2:.4f});"
with open(os.path.join(OUT_DIR, "ferritin_cross_kingdom_nj.nwk"), "w", encoding="utf-8") as f:
    f.write(newick + "\n")

def print_ascii(u, parent, dist, prefix="", is_last=True):
    conn = "+-- " if is_last else "|-- "
    if u in names:
        print(f"{prefix}{conn}{u} ({dist:.3f})")
        return
    lu = leaves_under(u, parent)
    canon = min(lu, all_set - lu, key=lambda x: (len(x), sorted(x)))
    bs = boot_counts.get(canon, None)
    tag = f"[bs={bs}%]" if bs is not None else "[node]"
    print(f"{prefix}{conn}{tag} ({dist:.3f})")
    children = [(nb, d) for nb, d in adj[u] if nb != parent]
    # sort children by clade size
    children.sort(key=lambda x: len(leaves_under(x[0], u)))
    new_pref = prefix + ("    " if is_last else "|   ")
    for idx, (nb, d) in enumerate(children):
        print_ascii(nb, u, d, new_pref, idx == len(children)-1)

print("=== NEIGHBOR-JOINING PHYLOGENETIC TREE (Kimura protein dist, 100 bootstraps, rooted on bacterial outgroup) ===")
print(f"Newick: {newick}\n")
print("ROOT")
print_ascii(u0, v0, d0/2, "", False)
print_ascii(v0, u0, d0/2, "", True)

# Print key clade bootstrap summary
print("\n=== KEY CLADE BOOTSTRAP SUPPORT ===")
clade_defs = {
    "Mucorales_CladeI_H-like (10 taxa)": frozenset(["Pblak_A0A162U993","Rdele_I1CM63","Rdele_I1C6F9","Rmicr_A0A2G4SSQ9","Rstol_A0A367IU06","Mcirc_S2KFA4","Lcory_A0A068SE08","Aglau_A0A168Q177","Aossi_A0A8H7BQT7","Srace_A0A1X2HDK2"]),
    "Mucorales_CladeII_L-like (5 taxa)": frozenset(["Rmicr_A0A2G4T6L1","Mcirc_S2J7C4","Lcory_A0A068S5M1","Aossi_A0A8H7EL92","Srace_A0A1X2HJA9"]),
    "Mucorales_CladeI+II (15 taxa)": frozenset(["Pblak_A0A162U993","Rdele_I1CM63","Rdele_I1C6F9","Rmicr_A0A2G4SSQ9","Rstol_A0A367IU06","Mcirc_S2KFA4","Lcory_A0A068SE08","Aglau_A0A168Q177","Aossi_A0A8H7BQT7","Srace_A0A1X2HDK2","Rmicr_A0A2G4T6L1","Mcirc_S2J7C4","Lcory_A0A068S5M1","Aossi_A0A8H7EL92","Srace_A0A1X2HJA9"]),
    "Metazoa (HuHF+HuLF+HoLF+CeFTN1+2)": frozenset(["HuHF_P02794","HuLF_P02792","HoLF_P02791","CeFTN2_Q9TYS3","CeFTN1_O16453"]),
    "Vertebrata (HuHF+HuLF+HoLF)": frozenset(["HuHF_P02794","HuLF_P02792","HoLF_P02791"]),
    "Mammal_L_chains (HuLF+HoLF)": frozenset(["HuLF_P02792","HoLF_P02791"]),
    "Nematoda (CeFTN2+CeFTN1)": frozenset(["CeFTN2_Q9TYS3","CeFTN1_O16453"]),
    "Bacteria_outgroup (EcFtnA+EcBfr)": frozenset(["EcFtnA_P0A998","EcBfr_P0ABD3"]),
}
for cname, cset in clade_defs.items():
    canon = min(cset, all_set - cset, key=lambda x: (len(x), sorted(x)))
    print(f"  {cname:38s}: in_tree={canon in obs_splits}, bootstrap={boot_counts.get(canon, 0)}%")

# =========================================================
# 2. QUANTITATIVE 3-FOLD & 4-FOLD PORE BOTTLENECK & CHARGE DISTRIBUTION IN 24-MERS
# =========================================================
print("\n=== QUANTITATIVE 24-MER PORE BOTTLENECK & 3-FOLD CHARGE DISTRIBUTION ===")
# Standard vdW radii (Bondi/HOLE defaults for heavy atoms)
VDW = {'C': 1.70, 'N': 1.55, 'O': 1.52, 'S': 1.80}
CHARGE_PH7 = {'D': -1.0, 'E': -1.0, 'K': +1.0, 'R': +1.0, 'H': +0.1} # His ~+0.1 at pH 7.0 (also report formal integer D/E vs K/R)

# Parse 4ZJK 24-mer BIOMT to get exact 24 symmetry operators and axes
rd_4zjk, _, biomt_4zjk, _ = parse_pdb_full(os.path.join(DATA_DIR, "4ZJK.pdb"), "A")
up2pdb_4zjk, _ = map_pdb_to_uniprot(rd_4zjk, load_fasta_seq("P02794"))
mats_24 = [(np.array(biomt_4zjk[mid])[:, :3], np.array(biomt_4zjk[mid])[:, 3]) for mid in sorted(biomt_4zjk.keys())]
ray3 = np.array([1.0, 1.0, 1.0]) / math.sqrt(3.0)
ray4 = np.array([0.0, 0.0, 1.0])

# Load all 7 core structures and superimpose onto 4ZJK chain A, then assemble 24-mer (heavy atoms)
struct_defs = [
    ("HuHF_P02794",      "4ZJK.pdb",          "A", "P02794"),
    ("HuLF_P02792",      "2FFX.pdb",          "J", "P02792"),
    ("HoLF_P02791",      "1IER.pdb",          "A", "P02791"),
    ("CeFTN2_Q9TYS3",    "7URH.pdb",          "A", "Q9TYS3"),
    ("CeFTN1_O16453",    "AF_O16453.pdb",     "A", "O16453"),
    ("Pblak_A0A162U993", "AF_A0A162U993.pdb", "A", "A0A162U993"),
    ("Rdele_I1CM63",     "AF_I1CM63.pdb",     "A", "I1CM63"),
]

# Build pairwise alignment of each structure to P02794 for superposition
seq_h = load_fasta_seq("P02794")

def measure_pore_24mer(label, fn, ch, acc, truncate_ctail=False):
    rd, _, _, _ = parse_pdb_full(os.path.join(DATA_DIR, fn), ch)
    seq = load_fasta_seq(acc)
    up2pdb, pdb2up = map_pdb_to_uniprot(rd, seq)
    if acc == "P02794":
        Rsup, tsup = np.eye(3), np.zeros(3)
    else:
        a1, a2, _ = nw_affine(seq_h, seq)
        P, Q = [], []
        i = j = 0
        for c1, c2 in zip(a1, a2):
            if c1 != '-': i += 1
            if c2 != '-': j += 1
            if c1 != '-' and c2 != '-' and i in up2pdb_4zjk and j in up2pdb:
                P.append(get_ca(rd, up2pdb[j])[0])
                Q.append(get_ca(rd_4zjk, up2pdb_4zjk[i])[0])
        P, Q = np.array(P), np.array(Q)
        Rsup, tsup, _ = kabsch(P, Q)
        mask = np.linalg.norm((P @ Rsup.T + tsup) - Q, axis=1) < 3.5
        Rsup, tsup, _ = kabsch(P[mask], Q[mask])

    # Collect monomer heavy atoms in 4ZJK frame
    mono_atoms = [] # (xyz, vdw, up_res, aa, aname)
    charged_sites = [] # (xyz, q, up_res, aa)
    for (pr, aa), atoms in rd.items():
        up_r = pdb2up.get(pr, pr)
        if truncate_ctail and up_r > 165:
            continue
        for aname, xyz, _ in atoms:
            el = aname[0]
            if el == 'H': continue
            pos = xyz @ Rsup.T + tsup
            mono_atoms.append((pos, VDW.get(el, 1.70), up_r, aa, aname))
            # Representative sidechain charge center for screened Coulomb estimate
            if aa == 'D' and aname == 'CG': charged_sites.append((pos, -1.0, up_r, aa))
            elif aa == 'E' and aname == 'CD': charged_sites.append((pos, -1.0, up_r, aa))
            elif aa == 'K' and aname == 'NZ': charged_sites.append((pos, +1.0, up_r, aa))
            elif aa == 'R' and aname == 'CZ': charged_sites.append((pos, +1.0, up_r, aa))
            elif aa == 'H' and aname == 'CE1': charged_sites.append((pos, +0.1, up_r, aa))

    # Measure vdW-subtracted pore radius along 3-fold axis (z = 42..64 A) and 4-fold axis (z = 41..58 A)
    # By 3-fold / 4-fold symmetry, min distance to the axis from ALL 24 subunits equals min distance from monomer A
    # (for atoms with z_proj > 0 near that axis) — let's still check full 24-mer explicitly for exactness!
    all_pos = np.array([a[0] for a in mono_atoms])
    all_vdw = np.array([a[1] for a in mono_atoms])
    all_meta = [(a[2], a[3], a[4]) for a in mono_atoms]

    def scan_axis(ray, z_min, z_max, step=0.25):
        # Assemble all 24 subunits' atoms that fall within 12 A of the axis segment
        pts_list, vdw_list, meta_list = [], [], []
        for R, t in mats_24:
            sub = all_pos @ R.T + t
            proj = sub @ ray
            in_z = (proj >= z_min - 6.0) & (proj <= z_max + 6.0)
            if not in_z.any(): continue
            sub_z = sub[in_z]
            proj_z = proj[in_z]
            perp = np.linalg.norm(sub_z - np.outer(proj_z, ray), axis=1)
            near = perp < 12.0
            if near.any():
                pts_list.append(sub_z[near])
                vdw_list.append(all_vdw[in_z][near])
                idxs = np.where(in_z)[0][near]
                meta_list.extend([all_meta[k] for k in idxs])
        pts = np.vstack(pts_list)
        vdws = np.concatenate(vdw_list)
        zs = np.arange(z_min, z_max + 1e-6, step)
        prof = []
        for z in zs:
            c = z * ray
            d = np.linalg.norm(pts - c, axis=1) - vdws
            k = int(np.argmin(d))
            prof.append((z, float(d[k]), meta_list[k]))
        b = min(prof, key=lambda x: x[1])
        return b, prof

    b3, prof3 = scan_axis(ray3, 43.0, 62.0)
    b4, prof4 = scan_axis(ray4, 41.0, 56.0)

    # Compute 3-fold lining formal charges (monomer residues with any heavy atom within r < 9.5A of ray3 and z in [40, 66])
    lining_res = {}
    for pos, _, up_r, aa, aname in mono_atoms:
        z = float(np.dot(pos, ray3))
        r = float(np.linalg.norm(pos - z * ray3))
        if 40.0 <= z <= 66.5 and r < 9.5:
            if up_r not in lining_res or r < lining_res[up_r][1]:
                lining_res[up_r] = (aa, r, z)
    acidic = sorted([(up_r, aa, r, z) for up_r, (aa, r, z) in lining_res.items() if aa in ('D', 'E')], key=lambda x: -x[3])
    basic  = sorted([(up_r, aa, r, z) for up_r, (aa, r, z) in lining_res.items() if aa in ('K', 'R')], key=lambda x: -x[3])
    hiss   = sorted([(up_r, aa, r, z) for up_r, (aa, r, z) in lining_res.items() if aa == 'H'], key=lambda x: -x[3])

    # Compute screened-Coulomb electrostatic potential V(z) (kT/e, eps=80, kappa=1/8 A^-1, 150mM NaCl) along 3-fold axis from ALL 24 subunits!
    # V = sum_i (l_B * q_i * exp(-kappa * d_i) / d_i), l_B = 7.1 A in water at 298K
    c_pos = np.array([c[0] for c in charged_sites])
    c_q   = np.array([c[1] for c in charged_sites])
    all_cpos = np.vstack([c_pos @ R.T + t for R, t in mats_24])
    all_cq   = np.tile(c_q, len(mats_24))
    l_B = 7.1  # Bjerrum length in water (A)
    kappa = 1.0 / 8.0 # Debye length ~8 A at 150 mM monovalent salt
    v_samples = {}
    for z in [64, 60, 56, 52, 48, 44, 40]:
        c = z * ray3
        d = np.maximum(np.linalg.norm(all_cpos - c, axis=1), 2.0)
        v = float(np.sum(l_B * all_cq * np.exp(-kappa * d) / d))
        v_samples[z] = v

    print(f"\n[{label}{'_noTail' if truncate_ctail else ''}]")
    print(f"  3-fold bottleneck: diam={2*b3[1]:.2f} A (r={b3[1]:.2f} A) at z={b3[0]:.1f} A -> {b3[2][1]}{b3[2][0]}.{b3[2][2]}")
    print(f"  4-fold bottleneck: diam={2*b4[1]:.2f} A (r={b4[1]:.2f} A) at z={b4[0]:.1f} A -> {b4[2][1]}{b4[2][0]}.{b4[2][2]}")
    print(f"  3-fold lining (r<9.5A, z=40-66.5A) per monomer -> Acidic({len(acidic)}x3={3*len(acidic)}): " +
          ", ".join(f"{aa}{u}(z={z:.0f},r={r:.1f})" for u,aa,r,z in acidic))
    print(f"                                                   Basic ({len(basic)}x3={3*len(basic)}): " +
          (", ".join(f"{aa}{u}(z={z:.0f},r={r:.1f})" for u,aa,r,z in basic) if basic else "none") +
          f" | His({len(hiss)}x3={3*len(hiss)}): " +
          (", ".join(f"{aa}{u}(z={z:.0f},r={r:.1f})" for u,aa,r,z in hiss) if hiss else "none"))
    net_pore = 3 * (len(basic) - len(acidic))
    print(f"  3-fold formal net charge (D/E vs K/R, per pore): {net_pore:+d}e")
    print(f"  Screened-Coulomb V(z) [kT/e, outer->inner]: " +
          " | ".join(f"z{z}:{v_samples[z]:+5.2f}" for z in [64, 60, 56, 52, 48, 44, 40]) +
          f" | V_min={min(v_samples.values()):+5.2f}")

for lb, fn, ch, acc in struct_defs:
    measure_pore_24mer(lb, fn, ch, acc, truncate_ctail=False)
for lb, fn, ch, acc in struct_defs[-2:]:
    measure_pore_24mer(lb, fn, ch, acc, truncate_ctail=True)
