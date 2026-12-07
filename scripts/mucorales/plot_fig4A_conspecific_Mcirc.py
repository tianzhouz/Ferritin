import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401

BASE = r"C:\Users\realm\.gemini\antigravity\scratch\Honours_Ferritin_Pipeline\pan_mucorales"
PDB_MCIRC = os.path.join(BASE, "conspecific_assemblies", "Mcirc_dimer_I_II.pdb")
PDB_2FFX  = r"C:\Users\realm\.gemini\antigravity\brain\95d0e784-a977-49e4-9679-a3cd1f5ea3f2\scratch\data\2FFX.pdb"
OUT_PNG   = os.path.join(BASE, "figures", "fig4A_conspecific_Mcirc_heterodimer.png")


def load_chain_ca_and_atoms(path, chain_id):
    cas = []
    atoms = {}
    with open(path, encoding="utf-8", errors="replace") as f:
        for l in f:
            if not l.startswith("ATOM"):
                continue
            if l[21] != chain_id or l[16] not in (" ", "A"):
                continue
            ri = int(l[22:26])
            an = l[12:16].strip()
            xyz = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
            atoms[(ri, an)] = xyz
            if an == "CA":
                cas.append(xyz)
    return np.array(cas), atoms


caA, atA = load_chain_ca_and_atoms(PDB_MCIRC, "A")
caB, atB = load_chain_ca_and_atoms(PDB_MCIRC, "B")

r52_nh2 = atA[(52, "NH2")]
d66_od1 = atB[(66, "OD1")]
d_sb = float(np.linalg.norm(r52_nh2 - d66_od1))

# Also load Mcirc Clade II staple (B: K135, E57, E101) and 2FFX Human L staple (J: K62, E107, E141)
k135 = atB[(135, "NZ")]
e57  = atB[(57, "OE1")]
e101 = atB[(101, "OE2")]
caJ, atJ = load_chain_ca_and_atoms(PDB_2FFX, "J")
k62  = atJ[(62, "NZ")]
e107 = atJ[(107, "OE1")]
e141 = atJ[(141, "OE1")]

fig = plt.figure(figsize=(13.8, 6.2), dpi=300)

# --- Panel A: Conspecific M. circinelloides Clade I / II Antiparallel Heterodimer ---
ax1 = fig.add_subplot(1, 2, 1, projection="3d")
ax1.plot(caA[:, 0], caA[:, 1], caA[:, 2], color="#1F77B4", lw=2.0, alpha=0.92, label="Chain A: Clade I S2KFA4 (Catalytic H-like)")
ax1.plot(caB[:, 0], caB[:, 1], caB[:, 2], color="#E76F51", lw=2.0, alpha=0.92, label="Chain B: Clade II S2J7C4 (L-like Paralog)")

# Highlight Arg52 <-> Asp66 salt bridge
ax1.plot([r52_nh2[0], d66_od1[0]], [r52_nh2[1], d66_od1[1]], [r52_nh2[2], d66_od1[2]],
         color="#C1121F", lw=3.2, label=f"A:Arg52.NH2 — B:Asp66.OD1 ({d_sb:.2f} Å)")
ax1.scatter(*r52_nh2, color="#1D3557", s=70, edgecolors="white", lw=0.8, zorder=10)
ax1.scatter(*d66_od1, color="#C1121F", s=70, edgecolors="white", lw=0.8, zorder=10)

mid = 0.5 * (r52_nh2 + d66_od1)
ax1.text(mid[0] + 2.5, mid[1] - 4.0, mid[2] + 3.0, f"A:Arg52 — B:Asp66\n({d_sb:.2f} Å)",
         color="#9B111E", fontsize=9, fontweight="bold",
         bbox=dict(boxstyle="round,pad=0.25", facecolor="#FFF5F5", edgecolor="#C1121F", lw=0.8))

# Highlight Clade II intra-bundle staple inside Chain B
ax1.plot([k135[0], e57[0]], [k135[1], e57[1]], [k135[2], e57[2]], color="#2A9D8F", lw=2.4, ls="--",
         label="Chain B Intra-bundle Staple: K135–E57/E101 (2.65/2.79 Å)")
ax1.plot([k135[0], e101[0]], [k135[1], e101[1]], [k135[2], e101[2]], color="#2A9D8F", lw=2.4, ls="--")
ax1.scatter(*k135, color="#2A9D8F", s=55, marker="^", edgecolors="#111", lw=0.6, zorder=10)

ax1.set_title("A. Conspecific M. circinelloides Clade I / II Heterodimer\n(S2KFA4 + S2J7C4, 4ZJK Octahedral 2-Fold Frame)", fontsize=10, fontweight="bold", pad=10)
ax1.set_xlabel("X (Å)", fontsize=8.5)
ax1.set_ylabel("Y (Å)", fontsize=8.5)
ax1.set_zlabel("Z (Å)", fontsize=8.5)
ax1.view_init(elev=22, azim=42)
ax1.legend(loc="upper left", fontsize=7.4, frameon=True)

# --- Panel B: Non-Homologous Convergent Intra-Bundle Salt Bridge (Human L 2FFX vs Mucorales Clade II) ---
ax2 = fig.add_subplot(1, 2, 2)
ax2.axis("off")
ax2.set_xlim(0, 10)
ax2.set_ylim(0, 10)
ax2.set_title("B. Convergent Intra-Bundle Salt-Bridge Replacement of FOC\n(Crystal Human L 2FFX vs Mucorales Clade II AFv6)", fontsize=10, fontweight="bold", pad=10)

# Draw schematic comparison boxes (crystal-verified distances)
# Left side: Mammalian L-chain (PDB: 2FFX & 1IER)
rect1 = plt.Rectangle((0.3, 4.9), 9.4, 4.4, facecolor="#F0F5FA", edgecolor="#1D4E89", lw=1.4, zorder=1)
ax2.add_patch(rect1)
ax2.text(0.6, 8.85, "Mammalian L-Ferritin (Crystal PDB: 2FFX Human L / 1IER Horse L)", fontsize=8.8, fontweight="bold", color="#1D4E89")
ax2.text(0.6, 8.20, "Cation Origin: Helix B (Lys62 in 2FFX; Lys58 in 1IER — replaces H-chain Glu62)", fontsize=8.0, color="#222")

# Three helix nodes for Mammalian L
nodes_m = [("Helix B\nLys62 (+)", 2.2, 6.4, "#D62828"), ("Helix C\nGlu107 (–)", 5.3, 7.1, "#1D4E89"), ("Helix D\nGlu141 (–)", 8.1, 6.1, "#1D4E89")]
ax2.annotate("", xy=(4.45, 7.0), xytext=(3.05, 6.55), arrowprops=dict(arrowstyle="<->", color="#D62828", lw=2.2))
ax2.annotate("", xy=(7.25, 6.15), xytext=(3.05, 6.32), arrowprops=dict(arrowstyle="<->", color="#D62828", lw=2.2))
ax2.text(3.75, 7.08, "2.73 Å (2FFX)\n2.80 Å (1IER)", ha="center", fontsize=7.6, fontweight="bold", color="#9B111E")
ax2.text(5.25, 5.45, "2.91 Å (2FFX)  |  3.10 Å (1IER)", ha="center", fontsize=7.6, fontweight="bold", color="#9B111E")
for lbl, x0, y0, col in nodes_m:
    ax2.text(x0, y0, lbl, ha="center", va="center", fontsize=8.0, fontweight="bold", color="white",
             bbox=dict(boxstyle="round,pad=0.35", facecolor=col, edgecolor="#111", lw=0.8), zorder=5)

# Bottom box: Mucorales Clade II (4/4 Families, 17/17 = 100% conserved Q136->K/R)
rect2 = plt.Rectangle((0.3, 0.3), 9.4, 4.2, facecolor="#FDF4EE", edgecolor="#C85A32", lw=1.4, zorder=1)
ax2.add_patch(rect2)
ax2.text(0.6, 4.05, "Mucorales Clade II Ferritin (4/4 Families AFv6; 17/17 = 100% Q136→K/R)", fontsize=8.8, fontweight="bold", color="#B84426")
ax2.text(0.6, 3.42, "Cation Origin: ORTHOGONAL Helix D (Lys139/135 or Arg139 — replaces Clade I Gln136)", fontsize=8.0, color="#222")

nodes_f = [("Helix B\nGlu58 (–)", 2.2, 2.2, "#1D4E89"), ("Helix C\nGlu102 (–)", 5.2, 2.55, "#1D4E89"), ("Helix D\nLys/Arg136 (+)", 8.1, 1.85, "#E76F51")]
ax2.annotate("", xy=(3.05, 2.12), xytext=(7.15, 1.82), arrowprops=dict(arrowstyle="<->", color="#B84426", lw=2.2))
ax2.annotate("", xy=(6.05, 2.42), xytext=(7.22, 2.02), arrowprops=dict(arrowstyle="<->", color="#B84426", lw=2.2))
ax2.text(4.75, 1.10, "2.65–2.72 Å (Rmicr 2.66, Mcirc 2.65, Lcory 2.70, Srace 2.72 Å)", ha="center", fontsize=7.4, fontweight="bold", color="#8A2D12")
ax2.text(6.80, 2.68, "2.72–2.80 Å", ha="center", fontsize=7.5, fontweight="bold", color="#8A2D12")
for lbl, x0, y0, col in nodes_f:
    ax2.text(x0, y0, lbl, ha="center", va="center", fontsize=8.0, fontweight="bold", color="white",
             bbox=dict(boxstyle="round,pad=0.35", facecolor=col, edgecolor="#111", lw=0.8), zorder=5)

fig.tight_layout()
plt.savefig(OUT_PNG, dpi=300, bbox_inches="tight")
plt.close()
print(f"Saved conspecific Fig.4A replacement: {OUT_PNG} (d_sb={d_sb:.3f} A)")
