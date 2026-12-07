import json
import os
import math
import shutil
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import sys

SCRATCH = r"C:\Users\realm\.gemini\antigravity\brain\95d0e784-a977-49e4-9679-a3cd1f5ea3f2\scratch"
DATA_DIR = os.path.join(SCRATCH, "data")
DELIV_SRC = os.path.join(SCRATCH, "deliverables")
PROJ = r"C:\Users\realm\.gemini\antigravity\scratch\Honours_Ferritin_Pipeline"

for sub in ["evolution", "structures_24mer", "structures_trimer_3fold", "apbs_inputs", "scripts", "figures"]:
    os.makedirs(os.path.join(PROJ, sub), exist_ok=True)

sys.path.insert(0, SCRATCH)
from full_msa_and_3d_audit import (
    nw_affine, load_fasta_seq, parse_pdb_full, map_pdb_to_uniprot, kabsch, get_ca
)

# 1. Copy verified MSA & NJ tree files into project evolution/
for fn in ["ferritin_core_7seq_msa.fasta", "ferritin_cross_kingdom_23seq_msa.fasta", "ferritin_cross_kingdom_nj.nwk"]:
    shutil.copy2(os.path.join(DELIV_SRC, fn), os.path.join(PROJ, "evolution", fn))

# 2. Load 4ZJK 24-mer octahedral BIOMT operators
AA1TO3 = {
    'A':'ALA','R':'ARG','N':'ASN','D':'ASP','C':'CYS','Q':'GLN','E':'GLU','G':'GLY',
    'H':'HIS','I':'ILE','L':'LEU','K':'LYS','M':'MET','F':'PHE','P':'PRO','S':'SER',
    'T':'THR','W':'TRP','Y':'TYR','V':'VAL'
}
VDW = {'C': 1.70, 'N': 1.55, 'O': 1.52, 'S': 1.80}

rd_4zjk, _, biomt_4zjk, _ = parse_pdb_full(os.path.join(DATA_DIR, "4ZJK.pdb"), "A")
seq_h = load_fasta_seq("P02794")
up2pdb_4zjk, _ = map_pdb_to_uniprot(rd_4zjk, seq_h)
mats_24 = [(mid, np.array(biomt_4zjk[mid])[:, :3], np.array(biomt_4zjk[mid])[:, 3]) for mid in sorted(biomt_4zjk.keys())]
ray3 = np.array([1.0, 1.0, 1.0]) / math.sqrt(3.0)

# Identify the 3 BIOMT indices forming the [1,1,1] 3-fold trimer (closest subunits to ray3)
ca_4zjk = np.array([get_ca(rd_4zjk, k)[0] for k in sorted(rd_4zjk.keys())])
trimer_mids = []
for mid, R, t in mats_24:
    sub = ca_4zjk @ R.T + t
    proj = sub @ ray3
    perp = np.linalg.norm(sub - np.outer(proj, ray3), axis=1)
    if (proj > 30.0).any() and perp[proj > 30.0].min() < 7.0:
        trimer_mids.append(mid)
print(f"Identified 3-fold trimer BIOMT IDs around [1,1,1]: {trimer_mids} (count={len(trimer_mids)})")
assert len(trimer_mids) == 3

CHAIN_IDS = "ABCDEFGHIJKLMNOPQRSTUVWX"

def write_pdb_assembly(out_path, atom_records, matrices):
    # atom_records: list of (aname, resname, resseq, xyz, element)
    serial = 1
    with open(out_path, "w", encoding="utf-8") as f:
        f.write("REMARK   1 Symmetry-assembled octahedral ferritin structure (aligned to 4ZJK canonical frame)\n")
        f.write("REMARK   2 Cage center = (0.0, 0.0, 0.0); 3-fold axis = [1,1,1]/sqrt(3); 4-fold axis = [0,0,1]\n")
        for c_idx, (_, R, t) in enumerate(matrices):
            ch = CHAIN_IDS[c_idx]
            for aname, resname, resseq, xyz, el in atom_records:
                p = xyz @ R.T + t
                name_fmt = f" {aname:<3s}" if len(aname) < 4 else f"{aname:<4s}"
                f.write(
                    f"ATOM  {serial:5d} {name_fmt} {resname:>3s} {ch}{resseq:4d}    "
                    f"{p[0]:8.3f}{p[1]:8.3f}{p[2]:8.3f}  1.00 20.00          {el:>2s}\n"
                )
                serial += 1
                if serial > 99999:
                    serial = 1
            f.write(f"TER   {serial:5d}      {atom_records[-1][1]:>3s} {ch}{atom_records[-1][2]:4d}\n")
            serial += 1
            if serial > 99999:
                serial = 1
        f.write("END\n")

targets = [
    ("HuHF_P02794_4ZJK",          "4ZJK.pdb",          "A", "P02794",     None),
    ("HuLF_P02792_2FFX",          "2FFX.pdb",          "J", "P02792",     None),
    ("HoLF_P02791_1IER",          "1IER.pdb",          "A", "P02791",     None),
    ("CeFTN2_Q9TYS3_7URH",        "7URH.pdb",          "A", "Q9TYS3",     None),
    ("CeFTN1_O16453_AF",          "AF_O16453.pdb",     "A", "O16453",     None),
    ("Pblak_A0A162U993_noTail",   "AF_A0A162U993.pdb", "A", "A0A162U993", 165),
    ("Pblak_A0A162U993_full",     "AF_A0A162U993.pdb", "A", "A0A162U993", None),
    ("Rdele_I1CM63_noTail",       "AF_I1CM63.pdb",     "A", "I1CM63",     165),
    ("Rdele_I1CM63_full",         "AF_I1CM63.pdb",     "A", "I1CM63",     None),
]

trimer_mats = [m for m in mats_24 if m[0] in trimer_mids]
profile_data = {}

for tag, fn, ch, acc, max_up in targets:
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

    atom_records = []
    mono_xyz = []
    mono_vdw = []
    charged_sites = []
    for (pr, aa), atoms in sorted(rd.items(), key=lambda x: x[0][0]):
        up_r = pdb2up.get(pr, pr)
        if max_up is not None and up_r > max_up:
            continue
        resname = AA1TO3.get(aa, "ALA")
        for aname, xyz, _ in atoms:
            el = aname[0]
            if el == 'H': continue
            pos = xyz @ Rsup.T + tsup
            # Use clean UniProt 1-based numbering across all structures for unambiguous cross-species comparison!
            atom_records.append((aname, resname, up_r, pos, el))
            mono_xyz.append(pos)
            mono_vdw.append(VDW.get(el, 1.70))
            if aa == 'D' and aname == 'CG': charged_sites.append((pos, -1.0))
            elif aa == 'E' and aname == 'CD': charged_sites.append((pos, -1.0))
            elif aa == 'K' and aname == 'NZ': charged_sites.append((pos, +1.0))
            elif aa == 'R' and aname == 'CZ': charged_sites.append((pos, +1.0))
            elif aa == 'H' and aname == 'CE1': charged_sites.append((pos, +0.1))

    pdb24 = os.path.join(PROJ, "structures_24mer", f"{tag}_24mer.pdb")
    pdb3  = os.path.join(PROJ, "structures_trimer_3fold", f"{tag}_3fold_trimer.pdb")
    write_pdb_assembly(pdb24, atom_records, mats_24)
    write_pdb_assembly(pdb3, atom_records, trimer_mats)
    print(f"Wrote {tag}: 24-mer ({len(atom_records)*24} atoms), 3-fold trimer ({len(atom_records)*3} atoms)")

    # Write APBS .in files (Full-Cage focusing + High-Res 3-fold Zoom focusing + Fast Trimer Web/Local)
    cage_in = f"""# APBS Input File - Full 24-mer Ferritin Nanocage ({tag})
# Generated by Antigravity/Gemini Pipeline (aligned to 4ZJK octahedral frame, center=[0,0,0])
# Prerequisite: pdb2pqr30 --ff=PARSE --titration-state-method=propka --with-ph=7.0 --drop-water {tag}_24mer.pdb {tag}_24mer.pqr
read
    mol pqr {tag}_24mer.pqr
end

elec name cage_global
    mg-auto
    dime 193 193 193
    cglen 200.0 200.0 200.0
    fglen 145.0 145.0 145.0
    cgcent mol 1
    fgcent mol 1
    mol 1
    lpbe
    bcfl sdh
    pdie 2.0
    sdie 78.54
    srfm smol
    chgm spl2
    sdens 10.0
    srad 1.4
    swin 0.3
    temp 298.15
    ion charge  1 conc 0.150 radius 2.0
    ion charge -1 conc 0.150 radius 1.8
    calcenergy total
    calcforce no
    write pot dx {tag}_24mer_pot
end

elec name pore3fold_zoom
    mg-auto
    dime 161 161 161
    cglen 190.0 190.0 190.0
    fglen 48.0 48.0 48.0
    cgcent 0.0 0.0 0.0
    fgcent 30.02 30.02 30.02
    mol 1
    lpbe
    bcfl sdh
    pdie 2.0
    sdie 78.54
    srfm smol
    chgm spl2
    sdens 10.0
    srad 1.4
    swin 0.3
    temp 298.15
    ion charge  1 conc 0.150 radius 2.0
    ion charge -1 conc 0.150 radius 1.8
    calcenergy no
    calcforce no
    write pot dx {tag}_3fold_zoom_pot
end

quit
"""
    trimer_in = f"""# APBS Input File - Fast 3-Fold Trimer Pore ({tag})
# Lightweight (~4,000 atoms) for rapid local APBS or server.poissonboltzmann.org execution
# Prerequisite: pdb2pqr30 --ff=PARSE --titration-state-method=propka --with-ph=7.0 --drop-water {tag}_3fold_trimer.pdb {tag}_3fold_trimer.pqr
read
    mol pqr {tag}_3fold_trimer.pqr
end

elec name trimer_3fold
    mg-auto
    dime 129 129 129
    cglen 120.0 120.0 120.0
    fglen 52.0 52.0 52.0
    cgcent mol 1
    fgcent 30.02 30.02 30.02
    mol 1
    lpbe
    bcfl sdh
    pdie 2.0
    sdie 78.54
    srfm smol
    chgm spl2
    sdens 10.0
    srad 1.4
    swin 0.3
    temp 298.15
    ion charge  1 conc 0.150 radius 2.0
    ion charge -1 conc 0.150 radius 1.8
    calcenergy total
    calcforce no
    write pot dx {tag}_trimer_3fold_pot
end

quit
"""
    with open(os.path.join(PROJ, "apbs_inputs", f"{tag}_24mer.in"), "w", encoding="utf-8") as f:
        f.write(cage_in)
    with open(os.path.join(PROJ, "apbs_inputs", f"{tag}_trimer.in"), "w", encoding="utf-8") as f:
        f.write(trimer_in)

    # Compute dense 3-fold axial pore radius r(z) and screened-Coulomb V(z) from full 24-mer (z=38..66 A)
    mono_xyz = np.array(mono_xyz)
    mono_vdw = np.array(mono_vdw)
    pts_all = np.vstack([mono_xyz @ R.T + t for _, R, t in trimer_mats])
    vdw_all = np.tile(mono_vdw, 3)
    c_pos = np.array([c[0] for c in charged_sites])
    c_q   = np.array([c[1] for c in charged_sites])
    all_cpos = np.vstack([c_pos @ R.T + t for _, R, t in mats_24])
    all_cq   = np.tile(c_q, 24)

    zs = np.arange(38.0, 66.5, 0.5)
    r_prof, v_prof = [], []
    l_B, kappa = 7.1, 1.0 / 8.0
    for z in zs:
        c = z * ray3
        r_prof.append(float(np.min(np.linalg.norm(pts_all - c, axis=1) - vdw_all)))
        d = np.maximum(np.linalg.norm(all_cpos - c, axis=1), 2.0)
        v_prof.append(float(np.sum(l_B * all_cq * np.exp(-kappa * d) / d)))
    profile_data[tag] = (zs, np.array(r_prof), np.array(v_prof))

# 3. Export CSV of pre-APBS 3-fold profiles
csv_path = os.path.join(PROJ, "apbs_inputs", "pre_apbs_3fold_profiles.csv")
zs_ref = profile_data["HuHF_P02794_4ZJK"][0]
tags_order = [t[0] for t in targets]
with open(csv_path, "w", encoding="utf-8") as f:
    header = ["z_axial_A"] + [f"{t}_rad_A" for t in tags_order] + [f"{t}_V_kTe" for t in tags_order]
    f.write(",".join(header) + "\n")
    for idx, z in enumerate(zs_ref):
        row = [f"{z:.2f}"] + [f"{profile_data[t][1][idx]:.3f}" for t in tags_order] + [f"{profile_data[t][2][idx]:.3f}" for t in tags_order]
        f.write(",".join(row) + "\n")

# 4. Generate publication-ready 2-panel comparison figure (3-fold pore radius & screened-Coulomb potential)
plot_specs = [
    ("HuHF_P02794_4ZJK",        "Human H-chain (4ZJK)",              "#1f77b4", "-",  2.0),
    ("HoLF_P02791_1IER",        "Horse L-chain (1IER)",              "#7f7f7f", "--", 1.6),
    ("CeFTN2_Q9TYS3_7URH",      "C. elegans FTN-2 (7URH)",           "#2ca02c", "-",  2.2),
    ("CeFTN1_O16453_AF",        "C. elegans FTN-1 (O16453 AF)",      "#98df8a", "--", 1.8),
    ("Pblak_A0A162U993_noTail", "P. blakesleeanus (A0A162U993)",     "#d62728", "-",  2.5),
    ("Rdele_I1CM63_noTail",     "R. delemar (I1CM63)",               "#9467bd", "-",  2.5),
    ("Pblak_A0A162U993_full",   "P. blakesleeanus (full w/ R180 tail)", "#ff9896", ":", 1.8),
]

fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(9.5, 8.2), sharex=True)
for tag, lbl, col, ls, lw in plot_specs:
    z, rad, pot = profile_data[tag]
    ax1.plot(z, rad, label=lbl, color=col, linestyle=ls, linewidth=lw)
    ax2.plot(z, pot, label=lbl, color=col, linestyle=ls, linewidth=lw)

# Annotate key structural landmarks along z
for ax in (ax1, ax2):
    ax.axvline(60.5, color="#888888", linestyle=":", linewidth=0.9, alpha=0.7)
    ax.axvline(51.5, color="#cc0000", linestyle=":", linewidth=0.9, alpha=0.7)
    ax.axvline(48.0, color="#cc0000", linestyle=":", linewidth=0.9, alpha=0.7)
    ax.axvline(45.5, color="#555555", linestyle=":", linewidth=0.9, alpha=0.7)
    ax.invert_xaxis() # Outer surface (left, ~65 A) -> Inner cavity (right, ~38 A)
    ax.grid(True, alpha=0.25)

ax1.text(60.3, 4.7, "Outer rim\n(Fungal D117)", fontsize=8, ha="center", color="#444444")
ax1.text(51.5, 4.7, "E129/E134\nbottleneck", fontsize=8, ha="center", color="#aa0000")
ax1.text(47.8, 4.0, "D126/D131", fontsize=8, ha="center", color="#aa0000")
ax1.text(45.2, 4.7, "Inner lip\n(Fungal A130 /\nFTN2 E131)", fontsize=7.5, ha="center", color="#444444")
ax1.axhline(0.77, color="#000000", linestyle="-.", linewidth=0.8, alpha=0.6)
ax1.text(39.0, 0.90, "Bare Fe2+ radius (0.77 A)", fontsize=8, ha="right")
ax1.set_ylabel("Effective Pore Radius r(z) [A]", fontsize=11)
ax1.set_ylim(0, 5.5)
ax1.set_title("Cross-Kingdom Ferritin 3-Fold Channel: Geometry & Pre-APBS Electrostatic Funnel (24-mer)", fontsize=12, fontweight="bold")
ax1.legend(loc="lower left", fontsize=8.3, ncol=2, framealpha=0.92)

ax2.axhline(0.0, color="#000000", linewidth=0.8)
ax2.set_ylabel("Screened-Coulomb V(z) [kT/e]\n(150 mM NaCl, eps=80)", fontsize=10.5)
ax2.set_xlabel("Radial Distance z Along 3-Fold Axis from 24-mer Center [A]  (Outer Surface  -->  Inner Cavity)", fontsize=11)
ax2.set_ylim(-8.5, 1.5)

plt.tight_layout()
fig_path = os.path.join(PROJ, "figures", "3fold_electrostatic_and_pore_comparison.png")
plt.savefig(fig_path, dpi=300)
plt.close()
print(f"Saved figure: {fig_path}")

# 5. Write turnkey APBS runner + OpenDX (.dx) 1D axial extractor script
runner_code = r'''"""
End-to-End PDB2PQR + APBS Electrostatic Pipeline & OpenDX (.dx) 3-Fold Axis Extractor
Honours Ferritin Project (Bio21 / Jameson Lab) - Generated by Antigravity/Gemini
Supports:
  - Mode '24mer' (full nanocage + 3-fold zoom box, ~10-20 min/protein on workstation/WSL)
  - Mode 'trimer' (3-fold trimer pore, <30 sec/protein, also compatible with server.poissonboltzmann.org)
Usage:
  python run_apbs_pipeline.py --mode trimer --run-apbs
  python run_apbs_pipeline.py --mode 24mer --extract-only   # after downloading .dx files from APBS web server
"""
import argparse
import glob
import math
import os
import shutil
import subprocess
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAY3 = np.array([1.0, 1.0, 1.0]) / math.sqrt(3.0)
RAY4 = np.array([0.0, 0.0, 1.0])

TARGETS = [
    "HuHF_P02794_4ZJK",
    "HuLF_P02792_2FFX",
    "HoLF_P02791_1IER",
    "CeFTN2_Q9TYS3_7URH",
    "CeFTN1_O16453_AF",
    "Pblak_A0A162U993_noTail",
    "Pblak_A0A162U993_full",
    "Rdele_I1CM63_noTail",
    "Rdele_I1CM63_full",
]

def read_opendx(dx_path):
    """Pure-Python APBS OpenDX (.dx) reader returning origin, delta (3x3), grid (nx,ny,nz)."""
    nx = ny = nz = 0
    origin = np.zeros(3)
    deltas = []
    values = []
    reading_data = False
    with open(dx_path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            if s.startswith("object 1 class gridpositions counts"):
                parts = s.split()
                nx, ny, nz = int(parts[-3]), int(parts[-2]), int(parts[-1])
            elif s.startswith("origin"):
                parts = s.split()
                origin = np.array([float(parts[1]), float(parts[2]), float(parts[3])])
            elif s.startswith("delta"):
                parts = s.split()
                deltas.append([float(parts[1]), float(parts[2]), float(parts[3])])
            elif s.startswith("object 3 class array"):
                reading_data = True
            elif s.startswith("attribute") or s.startswith("object \"potential\""):
                reading_data = False
            elif reading_data:
                values.extend(float(x) for x in s.split())
    delta = np.array(deltas)
    grid = np.array(values, dtype=np.float64).reshape((nx, ny, nz))
    return origin, delta, grid

def trilinear_sample(origin, delta, grid, xyz):
    """Trilinear interpolation of electrostatic potential (kT/e) at point xyz."""
    step = np.diag(delta)
    u = (xyz - origin) / step
    i0 = np.floor(u).astype(int)
    f = u - i0
    nx, ny, nz = grid.shape
    if np.any(i0 < 0) or i0[0] >= nx - 1 or i0[1] >= ny - 1 or i0[2] >= nz - 1:
        return float("nan")
    ix, iy, iz = i0
    fx, fy, fz = f
    c00 = grid[ix, iy, iz] * (1 - fx) + grid[ix + 1, iy, iz] * fx
    c01 = grid[ix, iy, iz + 1] * (1 - fx) + grid[ix + 1, iy, iz + 1] * fx
    c10 = grid[ix, iy + 1, iz] * (1 - fx) + grid[ix + 1, iy + 1, iz] * fx
    c11 = grid[ix, iy + 1, iz + 1] * (1 - fx) + grid[ix + 1, iy + 1, iz + 1] * fx
    c0 = c00 * (1 - fy) + c10 * fy
    c1 = c01 * (1 - fy) + c11 * fy
    return float(c0 * (1 - fz) + c1 * fz)

def run_pdb2pqr_and_apbs(mode="trimer"):
    pdb2pqr_exe = shutil.which("pdb2pqr30") or shutil.which("pdb2pqr")
    apbs_exe = shutil.which("apbs")
    if not pdb2pqr_exe or not apbs_exe:
        raise RuntimeError(
            "Missing binaries on PATH. Install in WSL/Conda:\n"
            "  conda install -c conda-forge apbs pdb2pqr\n"
            "OR upload structures_trimer_3fold/*.pdb to https://server.poissonboltzmann.org/ "
            "and place downloaded *.dx grids into apbs_inputs/, then run --extract-only."
        )
    work_dir = os.path.join(PROJ, "apbs_inputs")
    pdb_dir = os.path.join(PROJ, "structures_24mer" if mode == "24mer" else "structures_trimer_3fold")
    suffix = "24mer" if mode == "24mer" else "3fold_trimer"
    in_suffix = "24mer" if mode == "24mer" else "trimer"

    for tag in TARGETS:
        pdb_in = os.path.join(pdb_dir, f"{tag}_{suffix}.pdb")
        pqr_out = os.path.join(work_dir, f"{tag}_{suffix}.pqr")
        apbs_in = os.path.join(work_dir, f"{tag}_{in_suffix}.in")
        print(f"[PDB2PQR] {tag} ({mode})...")
        subprocess.run([
            pdb2pqr_exe, "--ff=PARSE", "--titration-state-method=propka",
            "--with-ph=7.0", "--drop-water", "--whitespace", pdb_in, pqr_out
        ], check=True)
        print(f"[APBS]    {tag} ({mode})...")
        subprocess.run([apbs_exe, apbs_in], cwd=work_dir, check=True)

def extract_all_dx(mode="trimer"):
    work_dir = os.path.join(PROJ, "apbs_inputs")
    dx_suffix = "3fold_zoom_pot.dx" if mode == "24mer" else "trimer_3fold_pot.dx"
    zs = np.arange(38.0, 66.5, 0.5)
    found = {}
    for tag in TARGETS:
        dx_path = os.path.join(work_dir, f"{tag}_{dx_suffix}")
        if not os.path.exists(dx_path):
            # also accept generic server filename <tag>*.dx
            matches = glob.glob(os.path.join(work_dir, f"{tag}*.dx"))
            dx_path = matches[0] if matches else None
        if dx_path and os.path.exists(dx_path):
            origin, delta, grid = read_opendx(dx_path)
            vals = [trilinear_sample(origin, delta, grid, z * RAY3) for z in zs]
            found[tag] = np.array(vals)
            print(f"[OK DX] {tag}: min V(z) = {np.nanmin(vals):+.2f} kT/e at z = {zs[np.nanargmin(vals)]:.1f} A")
    if not found:
        print("No .dx files found in apbs_inputs/. Run --run-apbs or copy web-server .dx outputs first.")
        return
    csv_out = os.path.join(work_dir, f"apbs_3fold_profiles_{mode}.csv")
    with open(csv_out, "w", encoding="utf-8") as f:
        f.write("z_axial_A," + ",".join(found.keys()) + "\n")
        for i, z in enumerate(zs):
            f.write(f"{z:.2f}," + ",".join(f"{found[k][i]:.4f}" for k in found) + "\n")
    plt.figure(figsize=(9, 5))
    for k, v in found.items():
        plt.plot(zs, v, label=k, linewidth=2.0)
    plt.gca().invert_xaxis()
    plt.axhline(0, color="k", linewidth=0.8)
    plt.xlabel("Axial Distance z Along 3-Fold Channel [A] (Outer -> Inner)")
    plt.ylabel("APBS Electrostatic Potential [kT/e]")
    plt.title(f"APBS Poisson-Boltzmann 3-Fold Channel Potential ({mode}, pH 7.0, 150 mM NaCl)")
    plt.legend(fontsize=8)
    plt.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(os.path.join(PROJ, "figures", f"apbs_3fold_profiles_{mode}.png"), dpi=300)
    print(f"Saved APBS profile CSV & PNG in {PROJ}")

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["trimer", "24mer"], default="trimer")
    ap.add_argument("--run-apbs", action="store_true")
    ap.add_argument("--extract-only", action="store_true")
    args = ap.parse_args()
    if args.run_apbs:
        run_pdb2pqr_and_apbs(args.mode)
    extract_all_dx(args.mode)
'''
with open(os.path.join(PROJ, "scripts", "run_apbs_pipeline.py"), "w", encoding="utf-8") as f:
    f.write(runner_code)

# 6. Write ChimeraX rendering script for publication-quality red-white-blue (-5 to +5 kT/e) 3-fold cutaways
cxc_code = """# ChimeraX Publication Rendering Script: Ferritin 3-Fold Channel APBS Electrostatics
# Open inside ChimeraX after APBS generates *_3fold_zoom_pot.dx (or *_trimer_3fold_pot.dx)
# All structures share the exact canonical 4ZJK octahedral coordinate frame:
#   Center = (0,0,0), 3-fold pore axis = [1,1,1]/sqrt(3)

set bgColor white
graphics silhouettes true width 1.5
lighting soft

# Example: Phycomyces blakesleeanus (A0A162U993, noTail)
# Replace filename stem for HuHF_P02794_4ZJK, CeFTN2_Q9TYS3_7URH, Rdele_I1CM63_noTail, etc.
open structures_24mer/Pblak_A0A162U993_noTail_24mer.pdb
open apbs_inputs/Pblak_A0A162U993_noTail_3fold_zoom_pot.dx

surface #1
color electrostatic #1 map #2 palette -5,red:0,white:5,blue
key red:-5 white:0 blue:+5 pos 0.05,0.08 size 0.25,0.035 fontSize 14 label "kT/e"

# Align camera directly down the [1,1,1] 3-fold symmetry axis (Outer Funnel View)
view orient
turn y -45
turn x 35.2644
cofr 30.02,30.02,30.02
zoom 1.4
save figures/Pblak_3fold_outer_apbs.png width 2400 height 2400 supersample 3

# Sagittal Cross-Section Cutaway through the 3-fold funnel (rotate 90 deg + clip front slab)
turn y 90
clip near -2.0 front
save figures/Pblak_3fold_cutaway_apbs.png width 2400 height 2400 supersample 3
"""
with open(os.path.join(PROJ, "scripts", "render_apbs_3fold.cxc"), "w", encoding="utf-8") as f:
    f.write(cxc_code)

# 7. Write concise structured evolution & pore summary markdown for Claude Desktop / Lead
summary_md = """# Ferritin Evolutionary MSA, Phylogenetic Tree & 3-Fold Electrostatic Audit
Generated by: Agent Gemini (Antigravity / Evolution & Structural Alignment)

## 1. Accession & Numbering Audit
- `P02792` = Human Ferritin L-chain (`2FFX`, PDB-UniProt = +3); Horse spleen L-chain (`1IER`, PDB-UniProt = -1) = **`P02791`**. Both included.
- `P90888` (*C. elegans* FTN-1 in plan §3) = **DELETED** in UniProt; active accession = **`O16453`** (`O16453_CAEEL`, 170 aa).
- `7URH` (*C. elegans* FTN-2): UniProt = PDB (offset 0). `4ZJK` (HuHF): UniProt - PDB = +1 (Met1 cleaved).

## 2. Phylogenetic Findings (23-seq Kimura NJ Tree, 100 Bootstraps)
- File: `evolution/ferritin_cross_kingdom_nj.nwk` & `evolution/ferritin_cross_kingdom_23seq_msa.fasta`.
- **Opisthokont H-type retention**: `A0A162U993` (*P. blakesleeanus*) and `I1CM63` (*R. delemar*, plus 95.1% identical WGD duplicate `I1C6F9`/`RO3G_08744`) share 48.3-50.6% identity with HuHF & CeFTN-2 (core RMSD 0.59-0.75 A), vs only 24-27% to *E. coli* FtnA/Bfr.
- **Convergent Mucorales Clade II (L-like, bs=100%)**: Nested inside Mucorales, multiple species (*R. microsporus*, *M. circinelloides*, *L. corymbifera*, *A. ossiformis*, *S. racemosum*) evolved an independent non-catalytic clade (`E23->Y/D`, `H61->L/M/R`, `Q136->K/R`) with **3-fold charge inversion** (`C125->R/K/L`, `D126->H`, `E129->K`).
- **Bacterial-like paralog in *P. blakesleeanus***: `A0ABR3B3D5` (173 aa) clusters with *E. coli* FtnA (`P0A998`) at **100% bootstrap**.

## 3. Quantitative 3-Fold Channel & Asn106-Homolog Summary (24-mer, pH 7.0)
| Protein | FOC (Site A/B) | FTN2-Asn106 eq | 3-Fold Bottleneck (vdW diam) | 3-Fold Acidic (per pore) | Formal Net (D/E vs K/R) | Pre-APBS V(z=60A outer) | Pre-APBS V_min (bottleneck) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| HuHF (`P02794`, 4ZJK) | E28,E63,H66,E108,Q142 | **V111** (V110) | 2.31 A (E135) | 12 (D124,D127,D132,E135) | -6e | -1.19 kT/e | -5.65 kT/e (z=52) |
| HoLF (`P02791`, 1IER) | Inactive (Y24,K59,G62) | **L107** (L106) | 1.15 A (E131) | 12 (D123,D128,E131,D136) | -12e | -1.50 kT/e | -6.27 kT/e (z=52) |
| CeFTN-2 (`Q9TYS3`, 7URH) | E23,E58,H61,E103,Q137 | **N106** (2.44A->FeA) | 1.24 A (E131) | 15 (D122,D127,E130,E131,D135) | -12e | -1.71 kT/e | -7.79 kT/e (z=48) |
| CeFTN-1 (`O16453`, AF) | E23,E58,H61,E103,Q137 | **N106** | 0.34 A (E131) | 12 (E118,D122,E131,E135; N127/Q130!) | -9e | -3.32 kT/e | -5.45 kT/e (z=44) |
| ***P. blakesleeanus* (`A0A162U993`, noTail)** | E23,E58,H61,E102,Q136 | **V105** (pLDDT 99) | **2.12 A (E129)** | **12** (D117,D121,D126,E129) | **-9e** | **-3.73 kT/e** | **-6.93 kT/e (z=52)** |
| ***R. delemar* (`I1CM63`, noTail)** | E23,E58,H61,E102,Q136 | **V105** (pLDDT 99) | **1.93 A (E129)** | **15** (D117,D121,D126,E129,E131) | **-12e** | **-3.84 kT/e** | **-7.13 kT/e (z=52)** |

## 4. Critical Modeling Warnings for APBS & Thesis Writing
1. **C-terminal Tail Artifact (`Pblak_A0A162U993`)**: Static AlphaFold disordered C-tail (`aa 166-182`, pLDDT 35-58) places `R180` inside the inner 3-fold exit (`r=3.0 A, z=42 A`), flipping `V(z=40 A)` from `-2.09` to `+0.59 kT/e`. Always run APBS on both `*_noTail` (aa 1-165, primary) and `*_full` (sensitivity control).
2. **Mechanistic Nuance on `Val105` vs `H2O2`/`H2O` (Flag for Claude_Desktop Ch4)**: In canonical HuHF (`Val110`), initial 2Fe(II) + O2 ferroxidase turnover actually generates a diferric-peroxo intermediate / H2O2 (2 Fe2+ : 1 O2), which is subsequently consumed/detoxified via 2Fe2+ + H2O2 -> 2Fe(III) + 2H2O and/or `Tyr34`-mediated electron transfer (4e- net). In *C. elegans* FTN-2 (`Asn106`), Mubarak et al. (2023) & Wainwright et al. (2026, *ChemistryEurope*) show `Asn106` forms direct second-sphere H-bonds (2.82-3.45 A to E23/E58/Q19/Q137) governing active-site solvent ordering, proton-coupled O2 reduction kinetics, and Fe3+ exit (N106V slows long-timescale Fe transfer). Recommend framing fungal **`Val105` + strictly conserved `Tyr30`** carefully as *"conserving the canonical mammalian HuHF redox/detoxification architecture (balancing H2O2 coupling/Tyr30 electron transfer and long-term mineral storage) rather than the nematode/diatom Asn106 fast-buffering specialization"*, rather than claiming Val105 alone guarantees zero H2O2 formation.
"""
with open(os.path.join(PROJ, "evolution", "phylogenetic_tree_and_msa_summary.md"), "w", encoding="utf-8") as f:
    f.write(summary_md)

print("ALL DELIVERABLES GENERATED SUCCESSFULLY IN:", PROJ)
