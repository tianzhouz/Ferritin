"""Reconstruct a ferritin cage from legacy PDB and measure fixed-axis pore radii.

Python >= 3.10, NumPy >= 1.24, matplotlib >= 3.7. Coordinates in angstroms.
"""
import argparse
from collections import defaultdict
import csv
from dataclasses import dataclass
import gzip
import hashlib
from itertools import product
import json
import math
from pathlib import Path
import re
import string
import tempfile

import numpy as np


# Elemental van der Waals radii (A). Protein heavy atoms only, no probe offset.
RADII = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "SE": 1.90}
CHAIN_IDS = string.ascii_uppercase + string.ascii_lowercase + string.digits


def biomt(lines, assembly):
    """Keep operator numbering local to each chain block and biomolecule."""
    active = False
    groups = []
    group = None
    for line in lines:
        if not line.startswith("REMARK 350 "):
            continue
        s = line[11:].strip()
        if s.startswith("BIOMOLECULE:"):
            active = assembly in re.split(r"[,\s]+", s.split(":", 1)[1].strip())
            group = None
        elif active and ("APPLY THE FOLLOWING TO CHAINS:" in s or s.startswith("AND CHAINS:")):
            if "APPLY THE FOLLOWING" in s:
                group = ([], {})
                groups.append(group)
            if group is None:
                raise ValueError("AND CHAINS without a matching APPLY block")
            for token in s.split(":", 1)[1].replace(",", " ").split():
                group[0].append(" " if token == "NULL" else token)
        elif active and s.startswith("BIOMT"):
            tag, op, *values = s.split()
            row = int(tag[-1]) - 1
            if group is None or len(values) != 4 or row not in (0, 1, 2):
                raise ValueError(f"Invalid BIOMT row: {s}")
            rows = group[1].setdefault(op, {})
            if row in rows:
                raise ValueError(f"Repeated BIOMT row: {s}")
            rows[row] = list(map(float, values))
    if not groups:
        raise ValueError(f"No REMARK 350 chain blocks for biomolecule {assembly}")
    for block, (chains, ops) in enumerate(groups, 1):
        if not chains or not ops:
            raise ValueError(f"Empty BIOMT block {block}")
        for op, rows in ops.items():
            if len(rows) != 3:
                raise ValueError(f"Incomplete BIOMT {block}/{op}")
            matrix = np.array([rows[i] for i in range(3)])
            r, t = matrix[:, :3], matrix[:, 3]
            if (not np.isfinite(matrix).all() or not np.allclose(r.T @ r, np.eye(3), atol=1e-4)
                    or abs(np.linalg.det(r) - 1) > 1e-4):
                raise ValueError(f"Invalid rigid transform {block}/{op}")
            for chain in chains:
                yield block, op, chain, r, t


def coordinates(lines):
    records = defaultdict(list)
    for line in lines:
        if line.startswith("ENDMDL"):
            break
        if line.startswith(("ATOM  ", "HETATM")):
            records[line[21]].append(line.ljust(80))
    return records


def analysis_atoms(lines, modified):
    """Choose one residue conformer; shared atoms survive the selection."""
    residues = defaultdict(list)
    for i, s in enumerate(lines):
        if s.startswith("HETATM") and (s[17:20], s[21:27]) not in modified:
            continue
        if float(s[54:60].strip() or 1) > 0:
            residues[s[22:27]].append(i)
    chosen, ca = [], {}
    for res, indices in residues.items():
        occ = defaultdict(list)
        for i in indices:
            s = lines[i]
            if s[16] != " ":
                occ[s[16]].append(float(s[54:60].strip() or 1))
        alt = min(occ, key=lambda k: (-np.mean(occ[k]), k)) if occ else " "
        atoms = {}
        for i in indices:
            s = lines[i]
            if s[16] not in (" ", alt):
                continue
            name = s[12:16].strip()
            element = s[76:78].strip().upper()
            if element in {"H", "D", "T"}:
                continue
            if element not in RADII:
                raise ValueError(f"Missing/unsupported polymer element in: {s}")
            if name not in atoms or s[16] == alt:
                atoms[name] = i
        chosen.extend(atoms.values())
        if "CA" in atoms and lines[atoms["CA"]][76:78].strip() == "C":
            ca[res] = atoms["CA"]
    return np.asarray(chosen, dtype=int), ca


@dataclass
class Copy:
    chain: str
    source: str
    block: int
    op: str
    lines: list
    xyz: np.ndarray
    selected: np.ndarray
    ca: dict


def assemble(lines, assembly):
    records = coordinates(lines)
    modified = {(s[12:15], s[16:17] + s[18:23]) for s in lines if s.startswith("MODRES")}
    cache, copies = {}, []
    for block, op, source, r, t in biomt(lines, assembly):
        if source not in records:
            raise ValueError(f"BIOMT names missing coordinate chain {source!r}")
        if source not in cache:
            raw = records[source]
            xyz = np.array([[float(s[j:j+8]) for j in (30, 38, 46)] for s in raw])
            cache[source] = xyz, *analysis_atoms(raw, modified)
        xyz, selected, ca = cache[source]
        if len(copies) >= len(CHAIN_IDS):
            raise ValueError("Too many distinct chains for legacy PDB")
        copies.append(Copy(CHAIN_IDS[len(copies)], source, block, op, records[source],
                           xyz @ r.T + t, selected, ca))
    count = sum(bool(c.ca) for c in copies)
    if count != 24:
        raise ValueError(f"Expected 24 protein chains with C-alpha atoms, obtained {count}")
    return copies


def symmetry(copies):
    """Fit rigid motions from equivalent CA sites, including identity-only ASUs."""
    chains = [c for c in copies if c.ca]
    keys = sorted(set.intersection(*(set(c.ca) for c in chains)))
    if len(keys) < 30:
        raise ValueError("Need >=30 shared C-alpha residue numbers/insertion codes across chains")
    clouds = np.array([c.xyz[[c.ca[k] for k in keys]] for c in chains])
    centers = clouds.mean(axis=1)
    center = centers.mean(axis=0)
    local = clouds - centers[:, None, :]
    candidates = {90: [], 120: []}
    angles, rmsds, center_errors = [], [], []
    for j, target in enumerate(local):
        u, _, vt = np.linalg.svd(local[0].T @ target)
        u[:, -1] *= np.sign(np.linalg.det(u @ vt))
        rot = u @ vt  # row-vector convention
        rmsds.append(float(np.sqrt(np.mean(np.sum((local[0] @ rot - target)**2, axis=1)))))
        center_errors.append(float(np.linalg.norm((center-centers[0]) @ rot + centers[j]-center)))
        angle = float(np.degrees(np.arccos(np.clip((np.trace(rot)-1)/2, -1, 1))))
        order = min((0, 90, 120, 180), key=lambda a: abs(a-angle))
        if abs(angle-order) > 5:
            raise ValueError(f"Non-octahedral relative subunit rotation: {angle:.2f} deg")
        angles.append(order)
        if order in candidates:
            _, _, vh = np.linalg.svd(rot - np.eye(3))
            candidates[order].append(vh[-1])
    counts = [angles.count(a) for a in (0, 90, 120, 180)]
    if counts != [1, 6, 8, 9] or max(rmsds) > 3 or max(center_errors) > 3:
        raise ValueError(f"Failed octahedral cage fit: rotation counts {counts}, "
                         f"max CA RMSD {max(rmsds):.2f} A, center error {max(center_errors):.2f} A")
    groups = []
    for axis in candidates[90]:
        for group in groups:
            dot = axis @ group[0]
            if abs(dot) > np.cos(np.deg2rad(5)):
                group.append(np.sign(dot) * axis)
                break
        else:
            groups.append([axis])
    if sorted(map(len, groups)) != [2, 2, 2]:
        raise ValueError("Fourfold rotations do not define three independent axes")
    axes = np.array([np.mean(group, axis=0) for group in groups])
    # Resolve symmetry-equivalent labels using the reference chain's relative position.
    reference = centers[0] - center
    axes = axes[np.argsort(-np.abs(axes @ reference))]
    axes[:2] *= np.where(axes[:2] @ reference < 0, -1, 1)[:, None]
    if np.linalg.det(axes) < 0:
        axes[-1] *= -1
    # Refine using all chain pairs. Averaging axis projectors removes the
    # arbitrary preference for one ASU chain in a slightly asymmetric cage.
    projectors = np.zeros((3, 3, 3))
    population = np.zeros(3, dtype=int)
    for i, moving in enumerate(local):
        for fixed in local[i+1:]:
            u, _, vt = np.linalg.svd(moving.T @ fixed)
            u[:, -1] *= np.sign(np.linalg.det(u @ vt))
            relative = u @ vt
            if abs((np.trace(relative)-1)/2) > np.sin(np.deg2rad(5)):
                continue
            _, _, vh = np.linalg.svd(relative - np.eye(3))
            v = vh[-1]
            k = int(np.argmax(np.abs(axes @ v)))
            projectors[k] += np.outer(v, v)
            population[k] += 1
    if not np.all(population == 24):
        raise ValueError(f"Unexpected fourfold fit counts across chain pairs: {population}")
    for k, scatter in enumerate(projectors):
        _, vecs = np.linalg.eigh(scatter)
        v = vecs[:, -1]
        axes[k] = v * np.sign(v @ axes[k])
    u, _, vt = np.linalg.svd(axes)
    basis = u @ vt  # rows are right-handed unit vectors in deposited coordinates
    diagonals = np.array(list(product((-1, 1), repeat=3))) / np.sqrt(3)
    cosines = np.abs(np.array(candidates[120]) @ (diagonals @ basis).T)
    matches = np.argmax(cosines[:, :4], axis=1)  # first four are unique unoriented lines
    if sorted(np.bincount(matches, minlength=4)) != [2, 2, 2, 2]:
        raise ValueError("Threefold rotations do not cover the four diagonal axes")
    errors = [np.max(np.degrees(np.arccos(np.clip(np.abs(v @ basis.T).max(), 0, 1))))
              for v in candidates[90]]
    errors.extend(np.degrees(np.arccos(np.clip(cosines.max(axis=1), 0, 1))))
    if max(errors) > 5:
        raise ValueError("Fitted rotation axes depart from ideal octahedral axes by >5 degrees")
    qc = dict(common_CA=len(keys), max_CA_fit_rmsd_A=max(rmsds),
              max_rotation_center_error_A=max(center_errors), max_axis_error_deg=float(max(errors)),
              rotation_counts_0_90_120_180=counts)
    return center, basis, diagonals, qc


def write_pdb(path, copies):
    serial = 0
    with path.open("w", encoding="ascii") as out:
        out.write("REMARK 950 ALIGNED FERRITIN BIOLOGICAL ASSEMBLY; SEE run.json\n")
        for c in copies:
            last_atom = max((i for i,s in enumerate(c.lines) if s.startswith("ATOM  ")), default=-1)
            for i, (s, pos) in enumerate(zip(c.lines, c.xyz)):
                serial += 1
                fields = "".join(f"{x:8.3f}" for x in pos)
                if serial > 99999 or len(fields) != 24:
                    raise ValueError("Coordinates exceed legacy PDB field limits")
                out.write(f"{s[:6]}{serial:5d}{s[11:21]}{c.chain}{s[22:30]}{fields}{s[54:80]}\n")
                if i == last_atom:
                    serial += 1
                    out.write(f"TER   {serial:5d}      {s[17:20]} {c.chain}{s[22:27]}\n")
        out.write("END\n")


def atom_cloud(copies):
    xyz, radii, labels = [], [], []
    for c in copies:
        xyz.extend(c.xyz[c.selected])
        for i in c.selected:
            s = c.lines[i]
            radii.append(RADII[s[76:78].strip().upper()])
            labels.append(f"{c.chain}/{s[17:20].strip()}{s[22:27].strip()}/{s[12:16].strip()}")
    return np.array(xyz), np.array(radii), labels


def measure(xyz, radii, labels, axis, name, outer, inner, depth):
    z = xyz @ axis
    perp2 = np.sum((xyz - z[:, None]*axis)**2, axis=1)
    def clearance(t):
        return np.sqrt(perp2 + (z-t)**2) - radii

    # The global minimum on a segment can be found exactly for every atom by
    # projecting its center onto the segment. The volume alone needs a grid.
    closest_t = np.clip(z, inner, outer)
    surface = clearance(closest_t)
    contact = int(surface.argmin())
    bottleneck_depth = outer - closest_t[contact]
    samples, profile = [], []
    for d in depth:
        raw = clearance(outer-d)
        k = int(raw.argmin())
        radius = max(0., raw[k])
        profile.append(radius)
        samples.append([name, d, outer-d, radius, raw[k], labels[k]])
    area = np.pi*np.square(profile)
    volume = np.sum(np.diff(depth)*(area[:-1]+area[1:])/2)
    summary = [name, *axis, max(0., surface[contact]), surface[contact],
               bottleneck_depth, closest_t[contact], labels[contact], volume,
               bool(closest_t[contact] in (inner, outer))]
    return samples, summary, profile


def write_csv(path, header, rows):
    with path.open("w", newline="", encoding="utf-8") as out:
        writer = csv.writer(out)
        writer.writerow(header)
        for row in rows:
            writer.writerow([f"{x:.6f}" if isinstance(x, (float, np.floating)) else x for x in row])


def run(args, folder):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    data = args.pdb.read_bytes()
    if data.startswith(b"\x1f\x8b"):
        data = gzip.decompress(data)
    lines = data.decode("ascii").splitlines()
    copies = assemble(lines, args.assembly)
    center, basis, diagonals, qc = symmetry(copies)
    for c in copies:
        c.xyz = (c.xyz - center) @ basis.T
    write_pdb(folder/"assembly24.pdb", copies)
    xyz, radii, labels = atom_cloud(copies)
    span = args.outer - args.inner
    depth = np.linspace(0, span, math.ceil(span/args.step) + 1)
    summary, samples = [], []
    fig, panels = plt.subplots(1, 2, figsize=(9, 3.9), sharey=True, constrained_layout=True)
    directions = [(3, diagonals), (4, np.vstack((np.eye(3), -np.eye(3))))]
    for panel, (fold, axes) in zip(panels, directions):
        profiles = []
        for j, axis in enumerate(axes, 1):
            rows, stats, profile = measure(xyz, radii, labels, axis, f"C{fold}_{j:02d}",
                                           args.outer, args.inner, depth)
            summary.append(stats)
            samples.extend(rows)
            profiles.append(profile)
        panel.fill_between(depth, np.min(profiles,axis=0), np.max(profiles,axis=0),
                           color="#87bfc4", alpha=0.65, label="Range across mouths")
        panel.plot(depth, np.mean(profiles,axis=0), color="#17556a", lw=2, label="Mean")
        panel.set(title=f"{fold}-fold ({len(axes)} mouths)", xlabel="Distance inward (Å)",
                  xlim=(0, span), ylim=(0, None))
        panel.grid(axis="y", alpha=0.25)
    panels[0].set_ylabel("On-axis free radius (Å)")
    panels[1].legend(frameon=False, fontsize=8)
    fig.suptitle(f"{args.pdb.name.split('.')[0]}   |   Fixed-axis pore geometry")
    fig.savefig(folder/"radius_profiles.png", dpi=220)
    plt.close(fig)
    write_csv(folder/"profiles.csv", ["mouth", "depth_A", "center_distance_A", "radius_A",
              "signed_clearance_A", "limiting_atom"], samples)
    write_csv(folder/"bottlenecks.csv", ["mouth", "ux","uy","uz", "bottleneck_radius_A",
              "signed_clearance_A","depth_A","center_distance_A","limiting_atom",
              "axis_volume_A3","at_window_edge"], summary)
    info = dict(input_name=args.pdb.name, input_decompressed_sha256=hashlib.sha256(data).hexdigest(),
                assembly=args.assembly, model="first", inner_A=args.inner, outer_A=args.outer,
                grid_spacing_A=float(depth[1]-depth[0]), element_radii_A=RADII,
                input_center_A=center.tolist(), aligned_basis_rows=basis.tolist(), symmetry=qc,
                geometry_atom_count=len(xyz), chain_map=[
                    dict(output=c.chain, source=c.source, block=c.block, operator=c.op,
                         atoms=len(c.xyz)) for c in copies])
    (folder/"run.json").write_text(json.dumps(info, indent=2), encoding="utf-8")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("pdb", type=Path, help="Deposited ASU PDB or PDB.gz with REMARK 350")
    p.add_argument("--assembly", default="1", help="Biomolecule ID (default 1)")
    p.add_argument("--out", required=True, type=Path, help="New output directory")
    p.add_argument("--inner", type=float, default=35, help="Inner radial limit in A (default 35)")
    p.add_argument("--outer", type=float, default=60, help="Outer radial limit in A (default 60)")
    p.add_argument("--step", type=float, default=.25, help="Maximum grid spacing in A (default 0.25)")
    a = p.parse_args()
    if not all(map(math.isfinite, (a.inner,a.outer,a.step))) or not (0 <= a.inner < a.outer and a.step > 0):
        p.error("Require finite 0 <= inner < outer and step > 0")
    if a.out.exists():
        p.error(f"Output already exists: {a.out}. Choose a new directory.")
    try:
        a.out.parent.mkdir(exist_ok=True, parents=True)
        with tempfile.TemporaryDirectory(dir=a.out.parent) as tmp:
            stage = Path(tmp)/"result"
            stage.mkdir()
            run(a, stage)
            stage.rename(a.out)
    except (ValueError, OSError, np.linalg.LinAlgError) as e:
        p.exit(1, f"Error: {e}\n")
    print(f"24 subunits, 8 threefold mouths, 6 fourfold mouths -> {a.out.resolve()}")


if __name__ == "__main__":
    main()
