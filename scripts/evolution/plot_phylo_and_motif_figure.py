import os
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import sys

SCRATCH = r"C:\Users\realm\.gemini\antigravity\brain\95d0e784-a977-49e4-9679-a3cd1f5ea3f2\scratch"
DATA_DIR = os.path.join(SCRATCH, "data")
PROJ = r"C:\Users\realm\.gemini\antigravity\scratch\Honours_Ferritin_Pipeline"
sys.path.insert(0, SCRATCH)
from full_msa_and_3d_audit import nw_affine, load_fasta_seq

# Parse the already-generated 23-seq aligned FASTA & Newick tree
fasta_path = os.path.join(PROJ, "evolution", "ferritin_cross_kingdom_23seq_msa.fasta")
nwk_path = os.path.join(PROJ, "evolution", "ferritin_cross_kingdom_nj.nwk")

alns = {}
cur = None
with open(fasta_path, encoding="utf-8") as f:
    for line in f:
        line = line.strip()
        if line.startswith(">"):
            cur = line[1:]
            alns[cur] = []
        elif cur:
            alns[cur].append(line)
alns = {k: "".join(v) for k, v in alns.items()}

# Simple recursive Newick parser
def parse_newick(s):
    s = s.strip().rstrip(";")
    idx = [0]
    def parse_node():
        children = []
        if s[idx[0]] == "(":
            idx[0] += 1
            while True:
                children.append(parse_node())
                if s[idx[0]] == ",":
                    idx[0] += 1
                elif s[idx[0]] == ")":
                    idx[0] += 1
                    break
        name = []
        while idx[0] < len(s) and s[idx[0]] not in ",):":
            name.append(s[idx[0]])
            idx[0] += 1
        length = 0.0
        if idx[0] < len(s) and s[idx[0]] == ":":
            idx[0] += 1
            num = []
            while idx[0] < len(s) and s[idx[0]] not in ",)":
                num.append(s[idx[0]])
                idx[0] += 1
            length = float("".join(num))
        return {"name": "".join(name), "length": length, "children": children}
    return parse_newick_root(s) if False else parse_node()

tree = parse_newick(open(nwk_path, encoding="utf-8").read())

# Assign y-coordinates to leaves and x-coordinates by cumulative branch length
leaves = []
def assign_coords(node, x=0.0):
    node["x"] = x
    if not node["children"]:
        node["y"] = len(leaves)
        leaves.append(node["name"])
    else:
        for ch in node["children"]:
            assign_coords(ch, x + ch["length"])
        node["y"] = np.mean([ch["y"] for ch in node["children"]])
assign_coords(tree, 0.0)

# Map Pblak_A0A162U993 1-based positions to MSA column indices
pblak_aln = alns["Pblak_A0A162U993"]
p2col = {}
c = 0
for col, ch in enumerate(pblak_aln):
    if ch != "-":
        c += 1
        p2col[c] = col

# Key motif columns anchored on Pblak numbering:
# FOC: E23, E58, H61, E102, Q136 | 2nd sphere: Y30, V105*(N106-eq) | 3-fold: D117, H113, C125, D126, E129, A130, T131
motif_cols = [
    (23,  "E23\nFOC"),
    (58,  "E58\nFOC"),
    (61,  "H61\nFOC"),
    (102, "E102\nFOC"),
    (136, "Q136\nFOC"),
    (30,  "Y30\n2nd"),
    (105, "V105*\nN106eq"),
    (117, "D117\n3F-out"),
    (113, "H113\n3F"),
    (125, "C125\n3F"),
    (126, "D126\n3F-bn"),
    (129, "E129\n3F-bn"),
    (131, "T/E131\n3F-in"),
]

# Color scheme by amino acid chemistry
def aa_color(aa):
    if aa in ("D", "E"): return "#e74c3c"   # acidic red
    if aa in ("K", "R"): return "#2980b9"   # basic blue
    if aa == "H":        return "#5dade2"   # His light blue
    if aa in ("V", "I", "L", "M", "A", "F", "W"): return "#f4d03f" # hydrophobic yellow/gold
    if aa in ("N", "Q", "S", "T", "Y"): return "#58d68d" # polar green
    if aa == "C":        return "#eb984e"   # Cys orange
    if aa == "G" or aa == "P": return "#d5d8dc"
    return "#f2f3f4"

# Clade label styling
CLADE_COLOR = {
    "EcBfr_P0ABD3": "#566573",
    "EcFtnA_P0A998": "#566573",
    "Pblak_A0ABR3B3D5": "#7d3c98",
    "CeFTN2_Q9TYS3": "#1e8449",
    "CeFTN1_O16453": "#1e8449",
    "HuHF_P02794": "#1f618d",
    "HuLF_P02792": "#2874a6",
    "HoLF_P02791": "#2874a6",
}
CLADE2 = {"Rmicr_A0A2G4T6L1","Mcirc_S2J7C4","Lcory_A0A068S5M1","Aossi_A0A8H7EL92","Srace_A0A1X2HJA9"}

def leaf_color(nm):
    if nm in CLADE_COLOR: return CLADE_COLOR[nm]
    if nm in CLADE2: return "#b03a2e"
    return "#d35400" # Mucorales Clade I H-like

PRETTY = {
    "EcBfr_P0ABD3":     "E. coli Bfr (P0ABD3)",
    "EcFtnA_P0A998":    "E. coli FtnA (P0A998)",
    "Pblak_A0ABR3B3D5": "P. blakesleeanus paralog (A0ABR3B3D5)",
    "CeFTN2_Q9TYS3":    "C. elegans FTN-2 (Q9TYS3 / 7URH)",
    "CeFTN1_O16453":    "C. elegans FTN-1 (O16453)",
    "HuHF_P02794":      "Human H-chain (P02794 / 4ZJK)",
    "HuLF_P02792":      "Human L-chain (P02792 / 2FFX)",
    "HoLF_P02791":      "Horse L-chain (P02791 / 1IER)",
    "Pblak_A0A162U993": "P. blakesleeanus (A0A162U993) ★",
    "Rdele_I1CM63":     "R. delemar (I1CM63 / RO3G_14254) ★",
    "Rdele_I1C6F9":     "R. delemar WGD dup (I1C6F9 / RO3G_08744)",
    "Rmicr_A0A2G4SSQ9": "R. microsporus Clade I (A0A2G4SSQ9)",
    "Rstol_A0A367IU06": "R. stolonifer Clade I (A0A367IU06)",
    "Mcirc_S2KFA4":     "M. circinelloides Clade I (S2KFA4)",
    "Lcory_A0A068SE08": "L. corymbifera Clade I (A0A068SE08)",
    "Aglau_A0A168Q177": "A. glauca Clade I (A0A168Q177)",
    "Aossi_A0A8H7BQT7": "A. ossiformis Clade I (A0A8H7BQT7)",
    "Srace_A0A1X2HDK2": "S. racemosum Clade I (A0A1X2HDK2)",
    "Rmicr_A0A2G4T6L1": "R. microsporus Clade II (A0A2G4T6L1)",
    "Mcirc_S2J7C4":     "M. circinelloides Clade II (S2J7C4)",
    "Lcory_A0A068S5M1": "L. corymbifera Clade II (A0A068S5M1)",
    "Aossi_A0A8H7EL92": "A. ossiformis Clade II (A0A8H7EL92)",
    "Srace_A0A1X2HJA9": "S. racemosum Clade II (A0A1X2HJA9)",
}

fig, (ax_t, ax_m) = plt.subplots(1, 2, figsize=(16.0, 9.5), gridspec_kw={"width_ratios": [1.35, 1.0]}, sharey=True)

max_x = 0.0
def draw_tree(node):
    global max_x
    max_x = max(max_x, node["x"])
    if node["children"]:
        ys = [ch["y"] for ch in node["children"]]
        ax_t.plot([node["x"], node["x"]], [min(ys), max(ys)], color="#333333", lw=1.3)
        for ch in node["children"]:
            ax_t.plot([node["x"], ch["x"]], [ch["y"], ch["y"]], color="#333333", lw=1.3)
            draw_tree(ch)
        if node["name"].isdigit() and int(node["name"]) >= 50:
            ax_t.text(node["x"] - 0.03, node["y"] - 0.14, f"{node['name']}%", fontsize=7.5,
                      ha="right", va="bottom", color="#1a5276", fontweight="bold",
                      bbox=dict(boxstyle="round,pad=0.08", facecolor="white", edgecolor="none", alpha=0.82))
    else:
        nm = node["name"]
        bold = "bold" if nm in ("Pblak_A0A162U993", "Rdele_I1CM63", "CeFTN2_Q9TYS3", "HuHF_P02794") else "normal"
        ax_t.text(node["x"] + 0.03, node["y"], PRETTY.get(nm, nm), fontsize=8.5,
                  va="center", ha="left", color=leaf_color(nm), fontweight=bold)

draw_tree(tree)
ax_t.set_xlim(-0.08, max_x + 1.38)
ax_t.set_ylim(-0.8, len(leaves) - 0.2)
ax_t.invert_yaxis()
ax_t.spines["top"].set_visible(False)
ax_t.spines["right"].set_visible(False)
ax_t.spines["left"].set_visible(False)
ax_t.set_yticks([])
ax_t.set_xlabel("Kimura Protein Evolutionary Distance (substitutions / site)", fontsize=10)
ax_t.set_title("Cross-Kingdom & Mucorales Ferritin NJ Phylogeny (100 Bootstraps)", fontsize=11.5, fontweight="bold", pad=12)

# Draw motif heatmap strip on right panel
n_cols = len(motif_cols)
for r_idx, nm in enumerate(leaves):
    seq_aln = alns[nm]
    for c_idx, (p_pos, _) in enumerate(motif_cols):
        aa = seq_aln[p2col[p_pos]]
        # Visual separator gap between FOC, 2nd sphere, and 3-fold
        x_off = c_idx + (0.35 if c_idx >= 5 else 0.0) + (0.35 if c_idx >= 7 else 0.0)
        rect = mpatches.FancyBboxPatch((x_off - 0.42, r_idx - 0.38), 0.84, 0.76,
                                       boxstyle="round,pad=0.02", facecolor=aa_color(aa), edgecolor="#ffffff", lw=0.6)
        ax_m.add_patch(rect)
        txt_col = "#ffffff" if aa in ("D", "E", "K", "R") else "#111111"
        ax_m.text(x_off, r_idx, aa, ha="center", va="center", fontsize=8.5, fontweight="bold", color=txt_col)

# Column headers
for c_idx, (_, hdr) in enumerate(motif_cols):
    x_off = c_idx + (0.35 if c_idx >= 5 else 0.0) + (0.35 if c_idx >= 7 else 0.0)
    ax_m.text(x_off, -0.95, hdr, ha="center", va="bottom", fontsize=7.5, fontweight="bold", color="#222222")

# Group headers above motif strip
ax_m.text(2.0, -2.05, "Ferroxidase Center (FOC)", ha="center", va="bottom", fontsize=8.8, fontweight="bold", color="#1a5276")
ax_m.text(5.85, -2.05, "2nd Sphere", ha="center", va="bottom", fontsize=8.8, fontweight="bold", color="#7d3c98")
ax_m.text(10.2, -2.05, "3-Fold Channel (Outer -> Inner)", ha="center", va="bottom", fontsize=8.8, fontweight="bold", color="#a93226")

ax_m.set_xlim(-0.7, n_cols + 0.4)
ax_m.axis("off")

# Chemistry & Clade legend at bottom
leg_patches = [
    mpatches.Patch(color="#e74c3c", label="Acidic (D/E)"),
    mpatches.Patch(color="#2980b9", label="Basic (K/R)"),
    mpatches.Patch(color="#5dade2", label="His (H)"),
    mpatches.Patch(color="#f4d03f", label="Hydrophobic (V/I/L/A/F/W)"),
    mpatches.Patch(color="#58d68d", label="Polar (N/Q/S/T/Y)"),
    mpatches.Patch(color="#eb984e", label="Cys (C)"),
]
fig.legend(handles=leg_patches, loc="lower center", ncol=6, fontsize=8.5, frameon=True, bbox_to_anchor=(0.5, 0.01))
plt.tight_layout(rect=[0.0, 0.055, 1.0, 0.96])
out_fig = os.path.join(PROJ, "figures", "fig1_phylogenetic_tree_and_motifs.png")
plt.savefig(out_fig, dpi=300)
plt.close()
print("Saved phylogeny + motif figure:", out_fig)

# Also write ChimeraX script for Ch3 s3.4 FOC & Asn106 vs Val105 3D superposition
cxc_foc = """# ChimeraX Publication Rendering Script: Ch3 s3.4 Ferroxidase Center & Asn106 vs Val105 Superposition
# Superimposes C. elegans FTN-2 (7URH), Human H-chain (4ZJK), P. blakesleeanus (A0A162U993), and R. delemar (I1CM63)

set bgColor white
graphics silhouettes true width 1.2
lighting soft

open 7urh
open 4zjk
open C:/Users/realm/.gemini/antigravity/brain/95d0e784-a977-49e4-9679-a3cd1f5ea3f2/scratch/data/AF_A0A162U993.pdb
open C:/Users/realm/.gemini/antigravity/brain/95d0e784-a977-49e4-9679-a3cd1f5ea3f2/scratch/data/AF_I1CM63.pdb

# Keep chain A only for crystal structures and matchmaker onto 7URH chain A
delete #1 & ~#1/A
delete #2 & ~#2/A
matchmaker #2/A to #1/A
matchmaker #3/A to #1/A
matchmaker #4/A to #1/A

hide atoms
cartoon style width 1.6 thickness 0.35
color #1/A #2ca02c target c
color #2/A #1f77b4 target c
color #3/A #d62728 target c
color #4/A #9467bd target c
transparency 70 target c

# Show FOC first-coordination-sphere + Tyr30/34 + Asn106/Val110/Val105 as sticks
show #1/A:19,23,30,58,61,103,106,137 atoms
show #2/A:23,27,34,62,65,107,110,141 atoms
show #3/A:19,23,30,58,61,102,105,136 atoms
show #4/A:19,23,30,58,61,102,105,136 atoms
show #1/A:201 | #2/A:201-202 atoms
style #1/A:201 | #2/A:201-202 sphere
color #1/A:201 | #2/A:201-202 #e67e22

# Highlight Asn106 (7URH) vs Val105 (Pblak/Rdele) vs Val110 (HuHF)
color byhetero
distance #1/A:106@ND2 #1/A:201@FE
distance #1/A:106@OD1 #1/A:23@OE2
distance #1/A:106@ND2 #1/A:58@OE2

view #1/A:23,58,61,103,106,137 pad 0.25
save figures/fig4_foc_asn106_vs_val105_superposition.png width 2400 height 2000 supersample 3
"""
with open(os.path.join(PROJ, "scripts", "render_foc_asn106_superposition.cxc"), "w", encoding="utf-8") as f:
    f.write(cxc_foc)
print("Saved ChimeraX FOC superposition script")
