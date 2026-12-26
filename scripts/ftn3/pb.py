"""Parameterize an aligned ferritin assembly and solve its protein-only LPBE."""
import argparse
from collections import Counter
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess

import numpy as np
from ferritin_pores import analysis_atoms, coordinates


def protein_input(pdb, target):
    chains = coordinates(pdb.read_text(encoding="ascii").splitlines())
    expected = {}
    excluded = Counter()
    with target.open("w", encoding="ascii") as out:
        for chain, lines in chains.items():
            excluded.update(s[17:20].strip() for s in lines if s.startswith("HETATM"))
            indices, ca = analysis_atoms(lines, set())
            if not len(indices):
                continue
            if not ca or chain == " ":
                raise ValueError("Expected named protein chains from ferritin_pores.py")
            for i in sorted(indices):
                s = lines[i]
                out.write(s[:16] + " " + s[17:] + "\n")
                if s[12:16].strip() == "CA":
                    key = chain, s[22:27].strip()
                    expected[key] = [float(s[j:j+8]) for j in (30, 38, 46)]
            out.write("TER\n")
        out.write("END\n")
    if len({k[0] for k in expected}) != 24:
        raise ValueError("Expected 24 assembled protein chains")
    return expected, excluded


def check_pqr(path, expected):
    positions, charges, radii = [], [], []
    ca = {}
    for row in path.read_text(encoding="ascii").splitlines():
        if not row.startswith(("ATOM ", "HETATM ")):
            continue
        rec, serial, atom, res, chain, residue, x, y, z, charge, radius = row.split()
        xyz = list(map(float, (x, y, z)))
        positions.append(xyz)
        charges.append(float(charge))
        radii.append(float(radius))
        if atom == "CA":
            ca[chain, residue] = xyz
    if ca.keys() != expected.keys() or not positions:
        raise ValueError("PQR residue coverage differs from the input assembly")
    if max(np.linalg.norm(np.subtract(ca[k], expected[k])) for k in ca) > 0.002:
        raise ValueError("PQR coordinate frame changed")
    xyz, radius = np.array(positions), np.array(radii)
    if (not np.isfinite(xyz).all() or not np.isfinite(charges).all()
            or not np.isfinite(radius).all() or min(radius) < 0 or max(radius) <= 0):
        raise ValueError("Invalid PQR coordinates or parameters")
    extent = np.max(np.abs(xyz) + radius[:, None])
    return extent, dict(pqr_atoms=len(xyz), residues=len(ca), total_charge_e=float(sum(charges)))


def apbs_input(n, fine, salt):
    coarse = 1.7*fine
    return f"""read
  mol pqr protein.pqr
end
elec
  mg-auto
  dime {n} {n} {n}
  cglen {coarse:.4f} {coarse:.4f} {coarse:.4f}
  fglen {fine:.4f} {fine:.4f} {fine:.4f}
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
  temp 293.15
  ion charge 1 conc {salt:.6f} radius 2.0
  ion charge -1 conc {salt:.6f} radius 2.0
  calcenergy no
  calcforce no
  write pot dx potential
end
quit
"""


def external(cmd, folder, filename):
    log = folder/filename
    env = dict(os.environ)
    env.setdefault("OMP_NUM_THREADS", "1")
    with log.open("wb") as stream:
        result = subprocess.run(cmd, cwd=folder, stdout=stream, stderr=subprocess.STDOUT, env=env)
    if result.returncode != 0:
        raise ValueError(f"{cmd[0]} exited {result.returncode}; inspect {log}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("geometry", type=Path, help="Directory produced by ferritin_pores.py")
    parser.add_argument("--out", required=True, type=Path, help="New run directory")
    parser.add_argument("--pdb2pqr", default="pdb2pqr", help="Executable name or path")
    parser.add_argument("--apbs", default="apbs", help="Executable name or path")
    parser.add_argument("--dime", type=int, default=129, help="Grid points per axis, 32k+1")
    parser.add_argument("--salt", type=float, default=0.15, help="1:1 electrolyte concentration, M")
    parser.add_argument("--ph", type=float, help="Use PROPKA for explicit pH (default: force-field states)")
    a = parser.parse_args()
    if (a.dime < 65 or (a.dime-1)%32 or not 0 <= a.salt < math.inf
            or (a.ph is not None and not 0 <= a.ph <= 14)):
        parser.error("Check --dime (>=65, 32k+1), --salt (>=0) and --ph (0..14)")
    executables = []
    for requested in (a.pdb2pqr, a.apbs):
        found = shutil.which(requested)
        if not found:
            parser.error(f"Executable not found: {requested}")
        executables.append(str(Path(found).resolve()))
    folder = a.out.resolve()
    pdb = a.geometry/"assembly24.pdb"
    geometry = json.loads((a.geometry/"run.json").read_text(encoding="utf-8"))
    folder.mkdir(parents=True, exist_ok=False)
    expected, excluded = protein_input(pdb, folder/"protein.pdb")
    cmd = [executables[0], "-m", "pdb2pqr", "--ff=PARSE", "--keep-chain", "--whitespace", "--nodebump", "--noopt"]
    if a.ph is not None:
        cmd += ["--titration-state-method=propka", f"--with-ph={a.ph}"]
    cmd += ["protein.pdb", "protein.pqr"]
    external(cmd, folder, "parameterization.log")
    extent, audit = check_pqr(folder/"protein.pqr", expected)
    length = 2*math.ceil(max(extent+8, geometry["outer_A"]+8))
    (folder/"apbs.in").write_text(apbs_input(a.dime, length, a.salt), encoding="ascii")
    metadata = dict(geometry_input=geometry["input_name"],
                    assembly_sha256=hashlib.sha256(pdb.read_bytes()).hexdigest(),
                    pdb2pqr_command=cmd, apbs_executable=executables[1],
                    protonation="force-field default" if a.ph is None else f"PROPKA pH {a.ph}",
                    excluded_HETATM=dict(excluded), salt_M=a.salt, dime=a.dime,
                    box_A=length, spacing_A=length/(a.dime-1), **audit)
    external([executables[1], "apbs.in"], folder, "apbs.log")
    maps = list(folder.glob("potential*.dx"))
    if len(maps) != 1 or maps[0].stat().st_size < 100:
        raise ValueError(f"Expected one potential grid; inspect {folder/'apbs.log'}")
    target = folder/"potential.dx"
    if maps[0] != target:
        maps[0].rename(target)
    with target.open("rb") as grid:
        digest = hashlib.sha256()
        for chunk in iter(lambda: grid.read(1 << 20), b""):
            digest.update(chunk)
    metadata["dx_sha256"] = digest.hexdigest()
    (folder/"solver.json").write_text(json.dumps(metadata, indent=2), encoding="utf-8")
    print(target)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError) as error:
        raise SystemExit(str(error))

