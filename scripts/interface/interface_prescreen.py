import json, math, warnings
from pathlib import Path
import numpy as np
from Bio.PDB import PDBParser, ShrakeRupley, NeighborSearch
from Bio.PDB.Structure import Structure
from Bio.PDB.Model import Model

warnings.filterwarnings("ignore")
D = Path(r"C:\Users\realm\.gemini\antigravity\scratch\Honours_Ferritin_Pipeline\pan_mucorales\conspecific_assemblies")
OUT = Path(r"C:\Users\realm\OneDrive\Desktop\Interface_prescreen_conspecific.json")
SPECIES = ["Rmicr", "Mcirc", "Lcory", "Srace"]
DIMERS = ["I_I", "II_II", "I_II"]
TRIMERS = ["I_I_I", "II_II_II", "I_I_II", "I_II_II"]
POS = {("ARG", "NH1"), ("ARG", "NH2"), ("ARG", "NE"), ("LYS", "NZ")}
NEG = {("ASP", "OD1"), ("ASP", "OD2"), ("GLU", "OE1"), ("GLU", "OE2")}
CHG = {("ARG", "CZ"): 1, ("LYS", "NZ"): 1, ("ASP", "CG"): -1, ("GLU", "CD"): -1}
parser = PDBParser(QUIET=True)
sr = ShrakeRupley(probe_radius=1.4, n_points=200)

def total_sasa(ent):
    sr.compute(ent, level="A")
    return sum(a.sasa for a in ent.get_atoms())

def isolated(chain):
    s = Structure("x"); m = Model(0); m.add(chain.copy()); s.add(m)
    return s

def analyse(path):
    s = parser.get_structure("s", str(path))
    model = s[0]
    chains = list(model)
    sasa_cplx = total_sasa(model)
    sasa_iso = sum(total_sasa(isolated(c)) for c in chains)
    bsa = sasa_iso - sasa_cplx
    atoms = [a for a in model.get_atoms()]
    ns = NeighborSearch(atoms)
    contacts = set(); clash22 = 0; cc_overlap = 0; hb = 0
    sb = {}
    for a, b in ns.search_all(4.0):
        ra, rb = a.get_parent(), b.get_parent()
        ca, cb = ra.get_parent().id, rb.get_parent().id
        if ca == cb:
            continue
        d = float(a - b)
        contacts.add((ca, ra.id[1], cb, rb.id[1]))
        if d < 2.2:
            clash22 += 1
        if a.element == "C" and b.element == "C" and d < 3.0:
            cc_overlap += 1
        if a.element in "NO" and b.element in "NO" and d <= 3.3:
            hb += 1
        ka, kb = (ra.get_resname(), a.get_id()), (rb.get_resname(), b.get_id())
        if (ka in POS and kb in NEG) or (ka in NEG and kb in POS):
            key = (ca, f"{ra.get_resname()}{ra.id[1]}", cb, f"{rb.get_resname()}{rb.id[1]}")
            if key not in sb or d < sb[key]:
                sb[key] = d
    heavy_pairs = 0
    for a, b in ns.search_all(4.0):
        if a.get_parent().get_parent().id != b.get_parent().get_parent().id:
            heavy_pairs += 1
    # simplified electrostatics: group charges, distance-dependent dielectric eps=4r, cutoff 12 A
    groups = []
    for r in model.get_residues():
        for a in r:
            k = (r.get_resname(), a.get_id())
            if k in CHG:
                groups.append((r.get_parent().id, CHG[k], a.coord))
    e = 0.0; n_att = 0; n_rep = 0
    for i in range(len(groups)):
        for j in range(i + 1, len(groups)):
            if groups[i][0] == groups[j][0]:
                continue
            r = float(np.linalg.norm(groups[i][2] - groups[j][2]))
            if r <= 12.0:
                q = groups[i][1] * groups[j][1]
                e += 332.0 * q / (4.0 * r * r)
                if r <= 6.0:
                    if q < 0: n_att += 1
                    else: n_rep += 1
    return {
        "dSASA_A2": round(bsa, 1),
        "heavy_atom_pairs_le4A": heavy_pairs,
        "residue_pairs_le4A": len(contacts),
        "interchain_N_O_pairs_le3.3A": hb,
        "salt_bridges_le4A": len([1 for v in sb.values() if v <= 4.0]),
        "salt_bridges_le5.5A_list": {f"{k[0]}:{k[1]}-{k[2]}:{k[3]}": round(v, 2) for k, v in sorted(sb.items(), key=lambda x: x[1]) if v <= 5.5},
        "severe_clashes_lt2.2A": clash22,
        "CC_overlaps_lt3.0A": cc_overlap,
        "coulomb_eps4r_kcal": round(e, 1),
        "charged_pairs_le6A_attractive": n_att,
        "charged_pairs_le6A_repulsive": n_rep,
        "n_chains": len(chains),
    }

res = {}
for sp in SPECIES:
    res[sp] = {}
    for dm in DIMERS:
        res[sp]["dimer_" + dm] = analyse(D / f"{sp}_dimer_{dm}.pdb")
    for tm in TRIMERS:
        res[sp]["3fold_" + tm] = analyse(D / f"{sp}_3fold_{tm}.pdb")
OUT.write_text(json.dumps(res, indent=1), encoding="utf-8")

def row(sp, key):
    r = res[sp][key]
    return f"{key:16s} dSASA={r['dSASA_A2']:7.1f} pairs={r['heavy_atom_pairs_le4A']:4d} SB<=4={r['salt_bridges_le4A']} clash<2.2={r['severe_clashes_lt2.2A']:3d} CCov={r['CC_overlaps_lt3.0A']:3d} Ecoul={r['coulomb_eps4r_kcal']:8.1f} att/rep={r['charged_pairs_le6A_attractive']}/{r['charged_pairs_le6A_repulsive']}"
for sp in SPECIES:
    print("==", sp)
    for k in res[sp]:
        print("  " + row(sp, k))
    for dm in DIMERS:
        print("  SB list", dm, res[sp]["dimer_" + dm]["salt_bridges_le5.5A_list"])
