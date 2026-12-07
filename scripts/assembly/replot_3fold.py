import os
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

PROJ = r"C:\Users\realm\.gemini\antigravity\scratch\Honours_Ferritin_Pipeline"
csv_path = os.path.join(PROJ, "apbs_inputs", "pre_apbs_3fold_profiles.csv")

with open(csv_path, encoding="utf-8") as f:
    rows = list(csv.DictReader(f))

zs = np.array([float(r["z_axial_A"]) for r in rows])

plot_specs = [
    ("HuHF_P02794_4ZJK",        "Human H-chain (4ZJK)",                "#1f77b4", "-",  2.0),
    ("HoLF_P02791_1IER",        "Horse L-chain (1IER)",                "#7f7f7f", "--", 1.6),
    ("CeFTN2_Q9TYS3_7URH",      "C. elegans FTN-2 (7URH)",             "#2ca02c", "-",  2.2),
    ("CeFTN1_O16453_AF",        "C. elegans FTN-1 (O16453 AF)",        "#98df8a", "--", 1.8),
    ("Pblak_A0A162U993_noTail", "P. blakesleeanus (A0A162U993)",       "#d62728", "-",  2.6),
    ("Rdele_I1CM63_noTail",     "R. delemar (I1CM63)",                 "#9467bd", "-",  2.6),
    ("Pblak_A0A162U993_full",   "P. blakesleeanus (w/ AF R180 tail)",  "#ff9896", ":",  1.9),
]

fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10.0, 8.6), sharex=True)
for tag, lbl, col, ls, lw in plot_specs:
    rad = np.array([float(r[f"{tag}_rad_A"]) for r in rows])
    pot = np.array([float(r[f"{tag}_V_kTe"]) for r in rows])
    ax1.plot(zs, rad, label=lbl, color=col, linestyle=ls, linewidth=lw)
    ax2.plot(zs, pot, label=lbl, color=col, linestyle=ls, linewidth=lw)

# Invert shared x-axis ONCE: Outer surface (left, 66 A) -> Inner cavity (right, 38 A)
ax1.set_xlim(66.5, 37.5)

for ax in (ax1, ax2):
    ax.axvline(60.5, color="#888888", linestyle=":", linewidth=0.9, alpha=0.75)
    ax.axvline(51.5, color="#cc0000", linestyle=":", linewidth=1.0, alpha=0.8)
    ax.axvline(48.0, color="#cc0000", linestyle=":", linewidth=0.9, alpha=0.75)
    ax.axvline(45.5, color="#555555", linestyle=":", linewidth=0.9, alpha=0.75)
    ax.grid(True, alpha=0.25)

ax1.text(60.5, 5.25, "Outer rim\n(Fungal D117)", fontsize=8.2, ha="center", va="top", color="#333333")
ax1.text(51.5, 5.25, "E129 / E134\nbottleneck", fontsize=8.2, ha="center", va="top", color="#aa0000", fontweight="bold")
ax1.text(48.0, 4.35, "D126 / D131", fontsize=8.0, ha="center", va="top", color="#aa0000")
ax1.text(45.1, 5.25, "Inner lip\n(Fungal A130 /\nFTN2 E131)", fontsize=7.8, ha="center", va="top", color="#333333")

ax1.axhline(0.77, color="#000000", linestyle="-.", linewidth=0.9, alpha=0.65)
ax1.text(66.0, 0.88, "Bare Fe2+ ionic radius (0.77 A)", fontsize=8.2, ha="left", va="bottom", color="#222222")
ax1.set_ylabel("Effective Pore Radius r(z) [A]", fontsize=11)
ax1.set_ylim(0.0, 5.6)
ax1.set_title("Cross-Kingdom Ferritin 3-Fold Channel: Geometry & Pre-APBS Electrostatic Funnel (24-mer)", fontsize=12, fontweight="bold", pad=10)

ax2.axhline(0.0, color="#000000", linewidth=0.9)
ax2.annotate("Static AF C-tail R180\nartifact (+0.59 kT/e)", xy=(41.0, 0.78), xytext=(44.8, 0.55),
             fontsize=7.8, color="#b22222", arrowprops=dict(arrowstyle="->", color="#b22222", lw=0.9))
ax2.annotate("Fungal D117 outer-mouth\nnegative enhancement", xy=(60.2, -3.8), xytext=(65.6, -6.2),
             fontsize=7.8, color="#5b2c6f", arrowprops=dict(arrowstyle="->", color="#5b2c6f", lw=0.9))
ax2.set_ylabel("Screened-Coulomb V(z) [kT/e]\n(150 mM NaCl, eps=80)", fontsize=10.5)
ax2.set_xlabel("Axial Distance z Along 3-Fold Channel from 24-mer Center [A]  (Outer Surface  --->  Inner Cavity)", fontsize=11)
ax2.set_ylim(-8.5, 1.8)

# Single clean shared legend placed between/below plots
handles, labels = ax1.get_legend_handles_labels()
fig.legend(handles, labels, loc="lower center", ncol=3, fontsize=8.8, frameon=True, bbox_to_anchor=(0.5, 0.01))

plt.tight_layout(rect=[0.0, 0.09, 1.0, 1.0])
out_png = os.path.join(PROJ, "figures", "3fold_electrostatic_and_pore_comparison.png")
plt.savefig(out_png, dpi=300)
plt.close()
print("Replotted cleanly:", out_png)
