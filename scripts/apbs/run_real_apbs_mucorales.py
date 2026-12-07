"""
Real Numerical APBS 3.5.0 + PDB2PQR Electrostatics Runner for Mucorales & Cross-Kingdom 24-mers.
Matches Codex's exact 7URH/8CU8 LPBE/PARSE/0.15M/129^3 parameterization for 100% apples-to-apples
comparability, plus adds a high-resolution 0.375 A 3-fold zoom grid for grid-convergence check.
"""
import hashlib
import json
import math
import os
import subprocess
import time
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

PROJ = r"C:\Users\realm\.gemini\antigravity\scratch\Honours_Ferritin_Pipeline"
PDB_DIR = os.path.join(PROJ, "structures_24mer")
RUN_ROOT = os.path.join(PROJ, "apbs_runs")
os.makedirs(RUN_ROOT, exist_ok=True)

PDB2PQR = r"C:\Users\realm\Documents\Codex\2026-11-29\gemini-3-8-dsh\work\pqr_env\Scripts\pdb2pqr.exe"
APBS    = r"C:\Users\realm\Documents\Codex\2026-11-29\gemini-3-8-dsh\work\apbs-bin\APBS-3.5.0.Windows\bin\apbs.exe"

TARGETS = [
    ("CeFTN2_Q9TYS3_7URH",      "CeFTN2_Q9TYS3_7URH_24mer.pdb"),
    ("HuHF_P02794_4ZJK",        "HuHF_P02794_4ZJK_24mer.pdb"),
    ("Pblak_A0A162U993_noTail", "Pblak_A0A162U993_noTail_24mer.pdb"),
    ("Rdele_I1CM63_noTail",     "Rdele_I1CM63_noTail_24mer.pdb"),
    ("Pblak_A0A162U993_full",   "Pblak_A0A162U993_full_24mer.pdb"),
]

C3_AXES = [np.array([sx, sy, sz], dtype=float) / math.sqrt(3.0) for sx in (-1, 1) for sy in (-1, 1) for sz in (-1, 1)]
C4_AXES = [
    np.array([1.0, 0.0, 0.0]), np.array([-1.0, 0.0, 0.0]),
    np.array([0.0, 1.0, 0.0]), np.array([0.0, -1.0, 0.0]),
    np.array([0.0, 0.0, 1.0]), np.array([0.0, 0.0, -1.0]),
]
RAY3_MAIN = np.array([1.0, 1.0, 1.0]) / math.sqrt(3.0)

def parse_pqr_stats(pqr_path):
    xs, qs, rs = [], [], []
    with open(pqr_path, encoding="ascii", errors="ignore") as f:
        for line in f:
            if line.startswith(("ATOM ", "HETATM ")):
                parts = line.split()
                x, y, z, q, r = map(float, parts[-5:])
                xs.append((x, y, z)); qs.append(q); rs.append(r)
    xyz = np.array(xs)
    rad = np.array(rs)
    extent = float(np.max(np.abs(xyz) + rad[:, None]))
    return len(xs), float(sum(qs)), extent

def read_opendx(dx_path):
    nx = ny = nz = 0
    origin = np.zeros(3)
    deltas = []
    vals = []
    reading = False
    with open(dx_path, encoding="utf-8", errors="ignore") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"): continue
            if s.startswith("object 1 class gridpositions counts"):
                p = s.split(); nx, ny, nz = int(p[-3]), int(p[-2]), int(p[-1])
            elif s.startswith("origin"):
                p = s.split(); origin = np.array([float(p[1]), float(p[2]), float(p[3])])
            elif s.startswith("delta"):
                p = s.split(); deltas.append([float(p[1]), float(p[2]), float(p[3])])
            elif s.startswith("object 3 class array"):
                reading = True
            elif s.startswith("attribute") or s.startswith('object "potential"'):
                reading = False
            elif reading:
                vals.extend(float(v) for v in s.split())
    return origin, np.array(deltas), np.array(vals, dtype=np.float64).reshape((nx, ny, nz))

def trilinear(origin, delta, grid, xyz):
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
    return float((c00 * (1 - fy) + c10 * fy) * (1 - fz) + (c01 * (1 - fy) + c11 * fy) * fz)

def write_apbs_in(path, fine_box):
    coarse_box = 1.7 * fine_box
    content = f"""read
  mol pqr protein.pqr
end
elec name global_129
  mg-auto
  dime 129 129 129
  cglen {coarse_box:.4f} {coarse_box:.4f} {coarse_box:.4f}
  fglen {fine_box:.4f} {fine_box:.4f} {fine_box:.4f}
  cgcent 0 0 0
  fgcent 0 0 0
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
  ion charge 1 conc 0.150000 radius 2.0
  ion charge -1 conc 0.150000 radius 2.0
  calcenergy no
  calcforce no
  write pot dx potential_global
end
elec name c3_zoom_129
  mg-auto
  dime 129 129 129
  cglen {coarse_box:.4f} {coarse_box:.4f} {coarse_box:.4f}
  fglen 48.0000 48.0000 48.0000
  cgcent 0 0 0
  fgcent 30.0222 30.0222 30.0222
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
  ion charge 1 conc 0.150000 radius 2.0
  ion charge -1 conc 0.150000 radius 2.0
  calcenergy no
  calcforce no
  write pot dx potential_c3zoom
end
quit
"""
    with open(path, "w", encoding="ascii") as f:
        f.write(content)

env = dict(os.environ)
env["OMP_NUM_THREADS"] = "4"

zs_c3 = np.arange(38.0, 66.5, 0.5)
zs_c4 = np.arange(38.0, 60.5, 0.5)
summary = {}
c3_zoom_profiles = {}
c3_glob_profiles = {}

for tag, pdb_name in TARGETS:
    t0 = time.time()
    tdir = os.path.join(RUN_ROOT, tag)
    os.makedirs(tdir, exist_ok=True)
    pdb_src = os.path.join(PDB_DIR, pdb_name)
    pqr_out = os.path.join(tdir, "protein.pqr")
    apbs_in = os.path.join(tdir, "apbs.in")

    print(f"\n=== [{tag}] PDB2PQR + APBS 3.5.0 ===")
    if not os.path.exists(pqr_out):
        with open(os.path.join(tdir, "pdb2pqr.log"), "wb") as lg:
            subprocess.run(
                [PDB2PQR, "--ff=PARSE", "--keep-chain", "--whitespace", "--nodebump", "--noopt", pdb_src, pqr_out],
                cwd=tdir, stdout=lg, stderr=subprocess.STDOUT, check=True, env=env
            )
    natoms, tot_q, extent = parse_pqr_stats(pqr_out)
    fine_box = float(2 * math.ceil(extent + 8.0))
    write_apbs_in(apbs_in, fine_box)

    dx_glob = os.path.join(tdir, "potential_global.dx")
    dx_zoom = os.path.join(tdir, "potential_c3zoom.dx")
    if not (os.path.exists(dx_glob) and os.path.exists(dx_zoom)):
        with open(os.path.join(tdir, "apbs.log"), "wb") as lg:
            subprocess.run([APBS, "apbs.in"], cwd=tdir, stdout=lg, stderr=subprocess.STDOUT, check=True, env=env)
        # APBS sometimes writes potential_global-PE0.dx or potential_global.dx
        for base, dst in [("potential_global", dx_glob), ("potential_c3zoom", dx_zoom)]:
            if not os.path.exists(dst):
                cands = [f for f in os.listdir(tdir) if f.startswith(base) and f.endswith(".dx")]
                if cands:
                    os.replace(os.path.join(tdir, cands[0]), dst)

    og, dg, gg = read_opendx(dx_glob)
    oz, dz, gz = read_opendx(dx_zoom)

    # Sample all 8 C3 axes and all 6 C4 axes on global 129^3 grid, plus [1,1,1] on high-res 0.375 A zoom grid
    c3_all = np.array([[trilinear(og, dg, gg, z * ax) for z in zs_c3] for ax in C3_AXES])
    c4_all = np.array([[trilinear(og, dg, gg, z * ax) for z in zs_c4] for ax in C4_AXES])
    c3_zoom = np.array([trilinear(oz, dz, gz, z * RAY3_MAIN) for z in zs_c3])

    c3_mean = c3_all.mean(axis=0)
    c3_min_per_axis = c3_all.min(axis=1)
    c4_min_per_axis = c4_all.min(axis=1)
    c3_zoom_profiles[tag] = c3_zoom
    c3_glob_profiles[tag] = c3_mean

    def val_at(arr, zs, target_z):
        idx = int(np.argmin(np.abs(zs - target_z)))
        return float(arr[idx])

    rec = {
        "pqr_atoms": natoms,
        "total_charge_e": round(tot_q, 2),
        "box_A_global": fine_box,
        "spacing_A_global": round(fine_box / 128.0, 5),
        "spacing_A_c3zoom": round(48.0 / 128.0, 5),
        "dx_global_sha256": hashlib.sha256(open(dx_glob, "rb").read()).hexdigest()[:16],
        "dx_c3zoom_sha256": hashlib.sha256(open(dx_zoom, "rb").read()).hexdigest()[:16],
        "C3_global_8axes_min_range_kBT": [round(float(c3_min_per_axis.min()), 2), round(float(c3_min_per_axis.max()), 2)],
        "C4_global_6axes_min_range_kBT": [round(float(c4_min_per_axis.min()), 2), round(float(c4_min_per_axis.max()), 2)],
        "C3_zoom_V_outer_z60": round(val_at(c3_zoom, zs_c3, 60.0), 2),
        "C3_zoom_V_E129_z51_5": round(val_at(c3_zoom, zs_c3, 51.5), 2),
        "C3_zoom_V_D126_z48": round(val_at(c3_zoom, zs_c3, 48.0), 2),
        "C3_zoom_V_inner_z44": round(val_at(c3_zoom, zs_c3, 44.0), 2),
        "C3_zoom_V_cavity_z40": round(val_at(c3_zoom, zs_c3, 40.0), 2),
        "C3_zoom_V_min": round(float(np.nanmin(c3_zoom)), 2),
        "C3_zoom_z_at_min_A": round(float(zs_c3[int(np.nanargmin(c3_zoom))]), 1),
        "elapsed_s": round(time.time() - t0, 1),
    }
    summary[tag] = rec
    print(f"  DONE in {rec['elapsed_s']}s | Q={rec['total_charge_e']:+.0f}e | box={fine_box:.0f}A")
    print(f"  Global 129^3 C3 min (8 axes): {rec['C3_global_8axes_min_range_kBT']} kT/e | C4 min (6 axes): {rec['C4_global_6axes_min_range_kBT']} kT/e")
    print(f"  Zoom 0.375A C3: z60={rec['C3_zoom_V_outer_z60']:+.2f} | z51.5={rec['C3_zoom_V_E129_z51_5']:+.2f} | z48={rec['C3_zoom_V_D126_z48']:+.2f} | z44={rec['C3_zoom_V_inner_z44']:+.2f} | z40={rec['C3_zoom_V_cavity_z40']:+.2f} | Vmin={rec['C3_zoom_V_min']:+.2f} at z={rec['C3_zoom_z_at_min_A']}A")

with open(os.path.join(RUN_ROOT, "apbs_real_results_summary.json"), "w", encoding="utf-8") as f:
    json.dump(summary, f, indent=2)

# Save CSV
csv_out = os.path.join(RUN_ROOT, "apbs_real_c3_zoom_profiles.csv")
with open(csv_out, "w", encoding="utf-8") as f:
    tags = [t[0] for t in TARGETS]
    f.write("z_axial_A," + ",".join(f"{t}_zoom_kTe,{t}_glob_kTe" for t in tags) + "\n")
    for i, z in enumerate(zs_c3):
        row = [f"{z:.2f}"]
        for t in tags:
            row.append(f"{c3_zoom_profiles[t][i]:.4f}")
            row.append(f"{c3_glob_profiles[t][i]:.4f}")
        f.write(",".join(row) + "\n")

# Plot publication-ready Real APBS 3-Fold Electrostatic Potential comparison!
specs = [
    ("HuHF_P02794_4ZJK",        "Human H-chain (4ZJK)",               "#1f77b4", "-",  2.2),
    ("CeFTN2_Q9TYS3_7URH",      "C. elegans FTN-2 (7URH)",            "#2ca02c", "-",  2.4),
    ("Pblak_A0A162U993_noTail", "P. blakesleeanus (A0A162U993 core)", "#d62728", "-",  2.8),
    ("Rdele_I1CM63_noTail",     "R. delemar (I1CM63 core)",           "#9467bd", "-",  2.8),
    ("Pblak_A0A162U993_full",   "P. blakesleeanus (full w/ R180 tail)", "#ff9896", "--", 2.0),
]

fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10.2, 8.4), sharex=True)
for tag, lbl, col, ls, lw in specs:
    ax1.plot(zs_c3, c3_zoom_profiles[tag], label=lbl, color=col, linestyle=ls, linewidth=lw)
    ax2.plot(zs_c3, c3_glob_profiles[tag], label=lbl, color=col, linestyle=ls, linewidth=lw)

ax1.set_xlim(66.5, 37.5)
for ax in (ax1, ax2):
    ax.axvline(60.5, color="#888888", linestyle=":", lw=0.9)
    ax.axvline(51.5, color="#cc0000", linestyle=":", lw=1.0)
    ax.axvline(48.0, color="#cc0000", linestyle=":", lw=0.9)
    ax.axvline(45.0, color="#555555", linestyle=":", lw=0.9)
    ax.axhline(0.0, color="#000000", lw=0.8)
    ax.grid(True, alpha=0.25)

ax1.set_title("Numerical APBS 3.5.0 Poisson-Boltzmann Potential Along Ferritin 3-Fold Channel (24-mer, PARSE, LPBE, 0.15 M NaCl)", fontsize=11.3, fontweight="bold", pad=10)
ax1.set_ylabel("High-Res Zoom APBS Potential\n(0.375 A grid) [kT/e]", fontsize=10.5)
ax2.set_ylabel("Global 24-mer APBS Potential\n(1.08 A grid, 8-axis mean) [kT/e]", fontsize=10.5)
ax2.set_xlabel("Axial Distance z Along 3-Fold Channel from 24-mer Center [A]  (Outer Surface  --->  Inner Cavity)", fontsize=11)

ymin1 = min(float(np.nanmin(c3_zoom_profiles[t])) for t, *_ in specs)
ax1.text(60.5, ymin1 * 0.12, "Outer rim\n(Fungal D117)", fontsize=8.0, ha="center", color="#333333")
ax1.text(51.5, ymin1 * 0.12, "E129 / E134\nbottleneck", fontsize=8.0, ha="center", color="#aa0000", fontweight="bold")
ax1.text(48.0, ymin1 * 0.25, "D126 / D131", fontsize=8.0, ha="center", color="#aa0000")
ax1.text(44.8, ymin1 * 0.12, "Inner lip\n(A130 / E131)", fontsize=7.8, ha="center", color="#333333")

handles, labels = ax1.get_legend_handles_labels()
fig.legend(handles, labels, loc="lower center", ncol=3, fontsize=8.8, frameon=True, bbox_to_anchor=(0.5, 0.01))
plt.tight_layout(rect=[0.0, 0.085, 1.0, 1.0])
fig_out = os.path.join(PROJ, "figures", "fig3_real_apbs_3fold_comparison.png")
plt.savefig(fig_out, dpi=300)
plt.close()
print("ALL REAL APBS RUNS & FIGURE COMPLETE:", fig_out)
