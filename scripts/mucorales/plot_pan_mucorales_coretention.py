import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.patches import Patch

BASE_DIR = r"C:\Users\realm\.gemini\antigravity\scratch\Honours_Ferritin_Pipeline\pan_mucorales"
FIG_DIR = os.path.join(BASE_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

with open(os.path.join(BASE_DIR, "pan_mucorales_audit_summary.json"), encoding="utf-8") as f:
    audit = json.load(f)
with open(os.path.join(BASE_DIR, "gse89305", "gse89305_ferritin_expression_summary.json"), encoding="utf-8") as f:
    rna = json.load(f)

# Load all canonical CSV to separate canonical Clade_II (n=17) cleanly from Clade_II_variant (n=2)
import csv
c1_rows, c2_rows = [], []
with open(os.path.join(BASE_DIR, "pan_mucorales_all_canonical_ferritins.csv"), encoding="utf-8") as f:
    for r in csv.DictReader(f):
        if r["clade"] == "Clade_I":
            c1_rows.append(r)
        elif r["clade"] == "Clade_II":
            c2_rows.append(r)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.5,
    "axes.titlesize": 10,
    "axes.titleweight": "bold",
    "axes.labelsize": 9,
    "axes.spines.top": False,
    "axes.spines.right": False,
})

fig = plt.figure(figsize=(14.5, 9.2), dpi=300)
gs = gridspec.GridSpec(2, 2, height_ratios=[1.25, 1.0], width_ratios=[1.35, 1.0], hspace=0.38, wspace=0.28)

# ---------------- PANEL A: 15 Strain-Matched Clade I / II Co-Retention Barcode ----------------
axA = fig.add_subplot(gs[0, :])
pairs = sorted(audit["paired_strains"], key=lambda x: (x["family"], x["organism"]))

fam_colors = {
    "Lichtheimiaceae": "#2A9D8F",
    "Mucoraceae": "#264653",
    "Rhizopodaceae": "#E76F51",
    "Syncephalastraceae": "#8E5572",
}

y_labels = []
pids = []
bar_colors = []
motifs_text = []
for p in pairs:
    org_short = p["organism"].replace("f. circinelloides (strain 1006PhL)", "f. circ. 1006PhL")
    if len(org_short) > 36:
        org_short = org_short[:35] + "."
    y_labels.append(f"{org_short}  [{p['clade_I_accs'][0]} / {p['clade_II_accs'][0]}]")
    pids.append(p["pair_identity_pct"])
    bar_colors.append(fam_colors.get(p["family"], "#555555"))
    m2 = p["clade_II_motifs"]
    motifs_text.append(
        f"FOC: E23->{m2['E23']}, H61->{m2['H61']}, Q136->{m2['Q136']}  |  "
        f"2-fold: R52->{m2['R52']}, D67={m2['D67']}  |  "
        f"3-fold: D117->{m2['D117']}, D126->{m2['D126']}, E129->{m2['E129']}"
    )

y_pos = np.arange(len(pairs))
bars = axA.barh(y_pos, pids, height=0.68, color=bar_colors, alpha=0.88, edgecolor="#222222", linewidth=0.5)
axA.set_yticks(y_pos)
axA.set_yticklabels(y_labels, fontsize=7.6)
axA.invert_yaxis()
axA.set_xlim(0, 118)
axA.set_xlabel("Clade I vs Clade II Pairwise Amino Acid Identity (%)")
axA.set_title("A. Pan-Mucorales Co-Retention of Clade I / Clade II Ferritin Gene Pairs (15 Strains, 7 Genera, 4 Families)", loc="left", pad=8)

for idx, (bar, pid, txt) in enumerate(zip(bars, pids, motifs_text)):
    axA.text(pid + 0.9, idx, f"{pid:.1f}%", va="center", ha="left", fontsize=7.5, fontweight="bold", color="#111111")
    axA.text(58.5, idx, txt, va="center", ha="left", fontsize=7.1, family="DejaVu Sans Mono", color="#1D3557",
             bbox=dict(boxstyle="round,pad=0.16", facecolor="#F4F6F8", edgecolor="#D0D7DE", linewidth=0.5))

axA.axvline(57.2, color="#CBD5E1", linestyle="--", linewidth=0.8)
axA.text(58.5, -0.85, "Clade II Convergent Signature (Canonical Pblak A0A162U993 Numbering)", fontsize=7.8, fontweight="bold", color="#1D3557")

legend_handles = [Patch(facecolor=c, edgecolor="#222", label=fam) for fam, c in fam_colors.items()]
axA.legend(handles=legend_handles, loc="upper right", bbox_to_anchor=(1.0, 1.135), frameon=True, fontsize=7.4, ncol=4, columnspacing=1.0, handlelength=1.2)

# ---------------- PANEL B: Order-Wide Motif Conservation Contrast ----------------
axB = fig.add_subplot(gs[1, 0])
features = [
    ("E23\n(FOC)", lambda r: r["site_E23"] == "E"),
    ("E58\n(FOC/SB)", lambda r: r["site_E58"] == "E"),
    ("H61\n(FOC)", lambda r: r["site_H61"] == "H"),
    ("E102\n(FOC/SB)", lambda r: r["site_E102"] == "E"),
    ("Q136\n(FOC)", lambda r: r["site_Q136"] == "Q"),
    ("Q136->K/R\n(Staple)", lambda r: r["site_Q136"] in ("K", "R")),
    ("R52\n(2-fold)", lambda r: r["site_R52"] == "R"),
    ("D67\n(2-fold)", lambda r: r["site_D67"] == "D"),
    ("D117\n(Outer 3F)", lambda r: r["site_D117"] == "D"),
    ("D126\n(Inner 3F)", lambda r: r["site_D126"] == "D"),
    ("E129->K\n(3F Inv.)", lambda r: r["site_E129"] == "K"),
]

c1_pct = [100.0 * sum(fn(r) for r in c1_rows) / len(c1_rows) for _, fn in features]
c2_pct = [100.0 * sum(fn(r) for r in c2_rows) / len(c2_rows) for _, fn in features]

x = np.arange(len(features))
w = 0.38
b1 = axB.bar(x - w/2, c1_pct, width=w, color="#1D4E89", label=f"Clade I Catalytic (n={len(c1_rows)})", edgecolor="#111", linewidth=0.5)
b2 = axB.bar(x + w/2, c2_pct, width=w, color="#E76F51", label=f"Clade II Non-Catalytic (n={len(c2_rows)})", edgecolor="#111", linewidth=0.5)

for bars_grp, dx in [(b1, -0.04), (b2, 0.04)]:
    for b in bars_grp:
        h = b.get_height()
        if h >= 5:
            axB.text(b.get_x() + b.get_width()/2 + dx, h + 1.8, f"{h:.0f}%", ha="center", va="bottom", fontsize=5.8, fontweight="bold")
        else:
            axB.text(b.get_x() + b.get_width()/2, 1.8, "0%", ha="center", va="bottom", fontsize=5.8, color="#666666")

axB.set_xticks(x)
axB.set_xticklabels([f[0] for f in features], fontsize=7.1)
axB.set_ylim(0, 118)
axB.set_ylabel("Conservation Across Mucorales (%)")
axB.set_title("B. Diagnostic Sequence Dichotomy: Clade I vs Clade II", loc="left", pad=6)
axB.legend(loc="upper center", ncol=2, fontsize=7.6, frameon=True)
axB.grid(axis="y", linestyle=":", alpha=0.5)

# ---------------- PANEL C: Empirical RNA-Seq Co-Expression (GSE89305) ----------------
axC = fig.add_subplot(gs[1, 1])
g1 = rna["genes"]["18998"]
g2 = rna["genes"]["266607"]

# Replicates: first 3 = +Burkholderia (wb), last 3 = Fungus alone
wb_1, al_1 = g1["cpm"][:3], g1["cpm"][3:]
wb_2, al_2 = g2["cpm"][:3], g2["cpm"][3:]

pos_c = np.array([0, 1, 2.4, 3.4])
means = [np.mean(al_1), np.mean(wb_1), np.mean(al_2), np.mean(wb_2)]
stds = [np.std(al_1, ddof=1), np.std(wb_1, ddof=1), np.std(al_2, ddof=1), np.std(wb_2, ddof=1)]
colors_c = ["#1D4E89", "#4A90D9", "#E76F51", "#F4A261"]

axC.bar(pos_c, means, yerr=stds, capsize=4, width=0.68, color=colors_c, alpha=0.85, edgecolor="#222", linewidth=0.6, error_kw={"linewidth": 1.0})
for xp, vals in zip(pos_c, [al_1, wb_1, al_2, wb_2]):
    jitter = np.array([-0.14, 0.0, 0.14])
    axC.scatter(xp + jitter, vals, color="#111111", s=22, zorder=5)

axC.set_yscale("log")
axC.set_ylim(1.0, 450)
axC.set_xticks(pos_c)
axC.set_xticklabels([
    "Clade I\nAlone\n(n=3)", "Clade I\n+Bact.\n(n=3)",
    "Clade II\nAlone\n(n=3)", "Clade II\n+Bact.\n(n=3)"
], fontsize=7.8)
axC.set_ylabel("Expression (CPM, log scale)")
axC.set_title("C. Replicated RNA-seq Co-Expression (R. microsporus GSE89305)", loc="left", pad=6)
axC.grid(axis="y", which="both", linestyle=":", alpha=0.45)

# Annotate exact means & ratio
axC.text(0.5, 225, f"Mean: {g1['cpm_mean_all']:.1f} CPM\n(86.1st pct; 6/6 libs)", ha="center", va="bottom", fontsize=7.3, fontweight="bold", color="#1D4E89",
         bbox=dict(boxstyle="round,pad=0.2", facecolor="#EEF4FB", edgecolor="#1D4E89", linewidth=0.6))
axC.text(2.9, 13.5, f"Mean: {g2['cpm_mean_all']:.2f} CPM\n(28.2nd pct; 6/6 libs)\nRatio I:II = {rna['cladeI_to_cladeII_cpm_ratio']['mean']:.1f}:1", ha="center", va="bottom", fontsize=7.3, fontweight="bold", color="#B84426",
         bbox=dict(boxstyle="round,pad=0.2", facecolor="#FDF2EE", edgecolor="#E76F51", linewidth=0.6))

fig.suptitle("Order-Wide Conservation & Empirical Co-Expression of Mucorales Clade I / Clade II Ferritin Paralogs", fontsize=11.5, fontweight="bold", y=0.985)
fig.text(0.5, 0.01, "Sources: Exhaustive UniProt Mucorales (taxid:4827) audit (n=66 hits -> 45 canonical Clade I/II); RNA-seq: NCBI GEO GSE89305 / PRJNA351268 (Lastovetsky et al., PNAS 2016).",
         ha="center", fontsize=7.4, color="#555555", style="italic")

out_png = os.path.join(FIG_DIR, "fig_pan_mucorales_coretention.png")
plt.savefig(out_png, dpi=300, bbox_inches="tight")
plt.close()
print("Saved figure:", out_png)
