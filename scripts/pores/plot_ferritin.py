"""Plot pore radius, sample an aligned APBS potential map, and draw pore sections."""
import argparse
import csv
from itertools import product
import hashlib
import json
from pathlib import Path
import re
import tempfile

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
import numpy as np

from ferritin_pores import write_csv


def read_dx(path):
    """APBS regular ASCII scalar OpenDX, with the last (z) index fastest."""
    shape, origin, deltas = None, None, []
    with path.open("rb") as stream:
        for line in stream:
            s = line.decode("ascii").strip()
            if "class gridpositions counts " in s:
                shape = tuple(map(int, s.split()[-3:]))
            elif s.startswith("origin "):
                origin = np.array(s.split()[1:], float)
            elif s.startswith("delta "):
                deltas.append(list(map(float, s.split()[1:])))
            elif "data follows" in s:
                count = re.search(r"rank\s+0\s+items\s+(\d+)\s+data follows\s*$", s)
                if not count or shape is None or min(shape) < 2 or int(count[1]) != np.prod(shape):
                    raise ValueError("Expected regular scalar OpenDX with matching grid counts")
                break
        else:
            raise ValueError("DX header has no scalar array")
        values = np.fromfile(stream, dtype=float, count=int(count[1]), sep=" ")
    matrix = np.array(deltas)
    if (matrix.shape != (3,3) or origin is None or origin.shape != (3,)
            or not np.isfinite(matrix).all() or not np.isfinite(origin).all()
            or abs(np.linalg.det(matrix)) < 1e-12):
        raise ValueError("Invalid DX grid basis or origin")
    if values.size != int(count[1]) or not np.isfinite(values).all():
        raise ValueError("Truncated or non-finite DX potential")
    return values.reshape(shape), origin, matrix


def interpolate(grid, points):
    values, origin, matrix = grid
    coords = (points - origin) @ np.linalg.inv(matrix)
    upper = np.array(values.shape) - 1
    if np.any(coords < -1e-7) or np.any(coords > upper + 1e-7):
        raise ValueError("A sample lies outside the DX box; check grid placement and coordinate frame")
    coords = np.clip(coords, 0, upper)
    low = np.minimum(np.floor(coords).astype(int), upper-1)
    frac = coords-low
    result = np.zeros(coords.shape[:-1])
    for offset in product((0,1), repeat=3):
        weight = np.prod(np.where(offset, frac, 1-frac), axis=-1)
        ix, iy, iz = np.moveaxis(low + offset, -1, 0)
        result += weight * values[ix, iy, iz]
    return result


def csv_rows(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def draw_profiles(ax, depth, series, ylabel, color):
    for y in series:
        ax.plot(depth, y, lw=0.8, color=color, alpha=0.35)
    ax.plot(depth, np.mean(series, axis=0), lw=2, color=color, label="Mean across mouths")
    ax.set(xlabel="Distance inward (Å)", ylabel=ylabel, xlim=(depth[0], depth[-1]))
    ax.grid(axis="y", alpha=0.2)


def digest(path):
    result = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1<<20), b""):
            result.update(block)
    return result.hexdigest()


def plot(geometry, dx, out):
    meta = json.loads((geometry/"run.json").read_text(encoding="utf-8"))
    title = meta["input_name"].split(".")[0]
    profiles = csv_rows(geometry/"profiles.csv")
    summary = csv_rows(geometry/"bottlenecks.csv")
    expected = {f"C{fold}_{i:02d}" for fold, n in ((3,8),(4,6)) for i in range(1,n+1)}
    if (len(summary) != 14 or {r["mouth"] for r in summary} != expected
            or {r["mouth"] for r in profiles} != expected):
        raise ValueError("Incomplete mouth tables")
    grid = None
    if dx:
        provenance = dx.parent/"solver.json"
        if provenance.exists():
            saved = json.loads(provenance.read_text(encoding="utf-8"))
            if (digest(geometry/"assembly24.pdb") != saved["assembly_sha256"]
                    or digest(dx) != saved["dx_sha256"]):
                raise ValueError("DX or aligned assembly differs from solver.json")
        grid = read_dx(dx)
    fig, axes = plt.subplots(2 if dx else 1, 2, squeeze=False, figsize=(9,6.8 if dx else 3.8),
                             constrained_layout=True, sharey="row")
    if dx:
        slices, panels = plt.subplots(1,2, figsize=(9.2,3.6), constrained_layout=True, sharey=True)
    sampled, bottlenecks = [], []
    reference_depth = None
    for col, fold in enumerate((3,4)):
        radii, voltages = [], []
        for s in (s for s in summary if s["mouth"].startswith(f"C{fold}_")):
            name = s["mouth"]
            group = [r for r in profiles if r["mouth"] == name]
            depth, distance, radius, clear = np.array([[float(r[k]) for k in
                ("depth_A","center_distance_A","radius_A","signed_clearance_A")] for r in group]).T
            if (len(depth) < 2 or not np.isfinite([depth,distance,radius,clear]).all()
                    or np.any(np.diff(depth) <= 0) or not np.allclose(depth+distance,meta["outer_A"])
                    or not np.allclose(radius, np.maximum(0,clear))):
                raise ValueError(f"Inconsistent profile for {name}")
            if reference_depth is None:
                reference_depth = depth
            if not np.array_equal(depth, reference_depth):
                raise ValueError("Mouths use different sample grids")
            radii.append(radius)
            if grid is None:
                continue
            u = np.array([float(s[k]) for k in ("ux","uy","uz")])
            u /= np.linalg.norm(u)
            points = distance[:,None]*u
            phi = interpolate(grid, points)
            voltages.append(phi)
            for i, p in enumerate(points):
                sampled.append([name,depth[i],*p,radius[i],clear[i],phi[i]])
            narrow = float(s["center_distance_A"])*u
            bottlenecks.append([name,float(s["depth_A"]),float(s["bottleneck_radius_A"]),
                                float(s["signed_clearance_A"]),float(interpolate(grid,narrow)),
                                phi[0],phi[-1],phi[-1]-phi[0]])
            if name.endswith("_01"):
                normal = np.eye(3)[np.argmin(np.abs(u))]
                lateral = np.cross(u,normal)
                lateral /= np.linalg.norm(lateral)
                y = np.linspace(-8,8,129)
                section = points[None,:,:]+y[:,None,None]*lateral
                heat = panels[col].pcolormesh(depth, y, interpolate(grid, section),
                            cmap="RdBu", vmin=-5, vmax=5, shading="auto", rasterized=True)
                panels[col].axhline(0, lw=0.7, color="black", linestyle=":")
                panels[col].set(title=name, xlabel="Distance inward (Å)", aspect="equal")
        draw_profiles(axes[0,col], depth, radii, "Fixed-axis radius (Å)", "#126378")
        axes[0,col].set(title=f"{fold}-fold · {len(radii)} mouths", ylim=(0,None))
        if grid is not None:
            draw_profiles(axes[1,col], depth, voltages, "Potential ($k_BT/e$)", "#813b70")
    fig.suptitle(f"{title}   |   Fixed-axis pore profiles")
    axes[0,0].legend(frameon=False, fontsize=8)
    fig.savefig(out/"pore_profiles.png", dpi=230)
    plt.close(fig)
    if grid is not None:
        panels[0].set_ylabel("Lateral offset (Å)")
        slices.suptitle(f"{title}   |   Longitudinal potential sections")
        slices.colorbar(heat, ax=panels, label="Potential ($k_BT/e$)", extend="both", shrink=0.8)
        slices.savefig(out/"pore_sections.png", dpi=230)
        plt.close(slices)
        write_csv(out/"axis_potential.csv", ["mouth","depth_A","x_A","y_A","z_A","radius_A",
                  "signed_clearance_A","potential_kBT_per_e"], sampled)
        write_csv(out/"mouth_potential.csv", ["mouth","bottleneck_depth_A","bottleneck_radius_A",
                  "signed_clearance_A","bottleneck_potential_kBT_per_e","outer_potential_kBT_per_e",
                  "inner_potential_kBT_per_e","inner_minus_outer_kBT_per_e"], bottlenecks)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("geometry", type=Path, help="Output directory of ferritin_pores.py")
    p.add_argument("--dx", type=Path, help="APBS potential, regular ASCII DX in the aligned PDB frame")
    p.add_argument("--out", type=Path, required=True, help="New plot directory")
    a = p.parse_args()
    if a.out.exists():
        p.error("Choose a new output directory")
    a.out.parent.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(dir=a.out.parent) as tmp:
        stage = Path(tmp)/"figures"
        stage.mkdir()
        plot(a.geometry, a.dx, stage)
        stage.rename(a.out)
    print(a.out.resolve())


if __name__ == "__main__":
    try:
        main()
    except (ValueError,OSError) as error:
        raise SystemExit(str(error))
