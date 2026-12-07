import csv
import json
import os
import sys
import numpy as np

BASE_DIR = r"C:\Users\realm\.gemini\antigravity\scratch\Honours_Ferritin_Pipeline\pan_mucorales"
AF_DIR = os.path.join(BASE_DIR, "alphafold_pairs")
OUT_PDB_DIR = os.path.join(BASE_DIR, "conspecific_assemblies")
os.makedirs(OUT_PDB_DIR, exist_ok=True)
DATA_DIR = r"C:\Users\realm\.gemini\antigravity\brain\95d0e784-a977-49e4-9679-a3cd1f5ea3f2\scratch\data"

sys.path.insert(0, BASE_DIR)
from analyze_pan_mucorales_pairs import gotoh_align, map_ref_positions, read_fasta_seq

AA3TO1 = {
    "ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G",
    "HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S",
    "THR":"T","TRP":"W","TYR":"Y","VAL":"V"
}

POS_ATOMS = {"ARG": {"NH1", "NH2", "NE"}, "LYS": {"NZ"}}
NEG_ATOMS = {"ASP": {"OD1", "OD2"}, "GLU": {"OE1", "OE2"}}


def parse_pdb_atoms(path, chain_filter=None):
    atoms = []
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            if not line.startswith("ATOM"):
                continue
            alt = line[16]
            if alt not in (" ", "A"):
                continue
            ch = line[21]
            if chain_filter and ch != chain_filter:
                continue
            name = line[12:16].strip()
            resn = line[17:20].strip()
            resi = int(line[22:26])
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
            occ = float(line[54:60]) if line[54:60].strip() else 1.0
            bf = float(line[60:66]) if line[60:66].strip() else 0.0
            elem = line[76:78].strip() if len(line) >= 78 else name[0]
            if elem == "H" or name.startswith("H"):
                continue
            atoms.append({
                "name": name, "resn": resn, "chain": ch, "resi": resi,
                "xyz": np.array([x, y, z], dtype=float), "occ": occ, "bf": bf, "elem": elem
            })
    return atoms


def parse_biomt(path):
    biomt = {}
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("REMARK 350   BIOMT"):
                row = int(line[18]) - 1
                idx = int(line[19:24])
                vals = [float(x) for x in line[24:].split()]
                biomt.setdefault(idx, np.zeros((3, 4), dtype=float))[row] = vals
    return biomt


def get_ca_seq_map(atoms):
    ca_map = {}
    seq_chars = []
    resis = []
    for a in atoms:
        if a["name"] == "CA":
            ca_map[a["resi"]] = a["xyz"]
            seq_chars.append(AA3TO1.get(a["resn"], "X"))
            resis.append(a["resi"])
    return "".join(seq_chars), resis, ca_map


def kabsch(P, Q):
    """Find R, t minimizing || (P @ R.T + t) - Q ||."""
    cP = P.mean(axis=0)
    cQ = Q.mean(axis=0)
    P0 = P - cP
    Q0 = Q - cQ
    H = P0.T @ Q0
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    t = cQ - cP @ R.T
    P_fit = P @ R.T + t
    rmsd = float(np.sqrt(np.mean(np.sum((P_fit - Q) ** 2, axis=1))))
    return R, t, rmsd


def transform_atoms(atoms, R, t, new_chain=None):
    out = []
    for a in atoms:
        na = dict(a)
        na["xyz"] = a["xyz"] @ R.T + t
        if new_chain is not None:
            na["chain"] = new_chain
        out.append(na)
    return out


def write_pdb(path, chains_atoms, remarks=None):
    lines = []
    if remarks:
        for r in remarks:
            lines.append(f"REMARK   1 {r}")
    serial = 1
    for atoms in chains_atoms:
        for a in atoms:
            name = a["name"]
            if len(name) < 4:
                name_fmt = f" {name:<3s}"
            else:
                name_fmt = f"{name:<4s}"
            x, y, z = a["xyz"]
            lines.append(
                f"ATOM  {serial:5d} {name_fmt} {a['resn']:>3s} {a['chain']}{a['resi']:4d}    "
                f"{x:8.3f}{y:8.3f}{z:8.3f}{a['occ']:6.2f}{a['bf']:6.2f}          {a['elem']:>2s}"
            )
            serial += 1
        lines.append("TER")
    lines.append("END")
    with open(path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")


def audit_dimer_interface(atoms_A, atoms_B):
    xyzA = np.array([a["xyz"] for a in atoms_A])
    xyzB = np.array([b["xyz"] for b in atoms_B])
    dmat = np.linalg.norm(xyzA[:, None, :] - xyzB[None, :, :], axis=-1)

    idx_4 = np.argwhere(dmat <= 4.0)
    idx_25 = np.argwhere(dmat < 2.5)
    idx_20 = np.argwhere(dmat < 2.0)

    res_pairs = set()
    resA_set = set()
    resB_set = set()
    for i, j in idx_4:
        a, b = atoms_A[i], atoms_B[j]
        res_pairs.add((a["resi"], a["resn"], b["resi"], b["resn"]))
        resA_set.add(a["resi"])
        resB_set.add(b["resi"])

    clashes_20 = []
    for i, j in idx_20:
        a, b = atoms_A[i], atoms_B[j]
        clashes_20.append(f"A:{a['resn']}{a['resi']}.{a['name']}-B:{b['resn']}{b['resi']}.{b['name']}={dmat[i,j]:.2f}A")

    # All inter-chain salt bridges (Arg/Lys <-> Asp/Glu) <= 5.0 A (best atom-pair per residue pair)
    sb_best = {}
    for i in range(len(atoms_A)):
        a = atoms_A[i]
        a_pos = a["resn"] in POS_ATOMS and a["name"] in POS_ATOMS[a["resn"]]
        a_neg = a["resn"] in NEG_ATOMS and a["name"] in NEG_ATOMS[a["resn"]]
        if not (a_pos or a_neg):
            continue
        for j in range(len(atoms_B)):
            b = atoms_B[j]
            b_pos = b["resn"] in POS_ATOMS and b["name"] in POS_ATOMS[b["resn"]]
            b_neg = b["resn"] in NEG_ATOMS and b["name"] in NEG_ATOMS[b["resn"]]
            if (a_pos and b_neg) or (a_neg and b_pos):
                dist = float(dmat[i, j])
                if dist <= 5.5:
                    key = (a["resn"], a["resi"], b["resn"], b["resi"])
                    if key not in sb_best or dist < sb_best[key][0]:
                        sb_best[key] = (dist, a["name"], b["name"])

    salt_bridges = [
        {
            "pair": f"A:{k[0]}{k[1]}.{v[1]} <-> B:{k[2]}{k[3]}.{v[2]}",
            "A_res": f"{k[0]}{k[1]}", "B_res": f"{k[2]}{k[3]}",
            "dist_A": round(v[0], 3)
        }
        for k, v in sorted(sb_best.items(), key=lambda kv: kv[1][0])
    ]

    # Also check same-charge repulsions <= 5.0 A across interface
    rep_best = {}
    for i in range(len(atoms_A)):
        a = atoms_A[i]
        a_pos = a["resn"] in POS_ATOMS and a["name"] in POS_ATOMS[a["resn"]]
        a_neg = a["resn"] in NEG_ATOMS and a["name"] in NEG_ATOMS[a["resn"]]
        if not (a_pos or a_neg):
            continue
        for j in range(len(atoms_B)):
            b = atoms_B[j]
            b_pos = b["resn"] in POS_ATOMS and b["name"] in POS_ATOMS[b["resn"]]
            b_neg = b["resn"] in NEG_ATOMS and b["name"] in NEG_ATOMS[b["resn"]]
            if (a_pos and b_pos) or (a_neg and b_neg):
                dist = float(dmat[i, j])
                if dist <= 5.5:
                    key = (a["resn"], a["resi"], b["resn"], b["resi"])
                    if key not in rep_best or dist < rep_best[key][0]:
                        rep_best[key] = (dist, a["name"], b["name"])
    repulsions = [
        {"pair": f"A:{k[0]}{k[1]}.{v[1]} <-> B:{k[2]}{k[3]}.{v[2]}", "dist_A": round(v[0], 3)}
        for k, v in sorted(rep_best.items(), key=lambda kv: kv[1][0])
    ]

    return {
        "heavy_atom_pairs_le_4A": int(len(idx_4)),
        "residue_pairs_le_4A": int(len(res_pairs)),
        "residues_A": int(len(resA_set)),
        "residues_B": int(len(resB_set)),
        "contacts_lt_2.5A": int(len(idx_25)),
        "severe_clashes_lt_2.0A": int(len(idx_20)),
        "min_heavy_dist_A": round(float(dmat.min()), 3),
        "clashes_lt_2.0A_list": clashes_20[:10],
        "salt_bridges_le_5.5A": salt_bridges,
        "same_charge_repulsions_le_5.5A": repulsions,
    }


def audit_intrabundle_staple(atoms, pmap_pblak):
    """Measure intra-bundle distances from Q136->K/R to E58 and E102 in Clade II monomer."""
    by_res = {}
    for a in atoms:
        by_res.setdefault(a["resi"], {})[a["name"]] = a
    res = {}
    q_aa, q_idx = pmap_pblak[136]
    e58_aa, e58_idx = pmap_pblak[58]
    e102_aa, e102_idx = pmap_pblak[102]
    res["Q136_site"] = f"{q_aa}{q_idx}"
    res["E58_site"] = f"{e58_aa}{e58_idx}"
    res["E102_site"] = f"{e102_aa}{e102_idx}"
    if q_idx in by_res:
        q_atoms = [v for k, v in by_res[q_idx].items() if k in ("NZ", "NH1", "NH2", "NE", "NE2", "OE1")]
        for label, tidx in [("to_E58", e58_idx), ("to_E102", e102_idx)]:
            if tidx in by_res:
                t_atoms = [v for k, v in by_res[tidx].items() if k in ("OE1", "OE2", "OD1", "OD2")]
                best = None
                for qa in q_atoms:
                    for ta in t_atoms:
                        d = float(np.linalg.norm(qa["xyz"] - ta["xyz"]))
                        if best is None or d < best[0]:
                            best = (d, qa["name"], ta["name"])
                if best:
                    res[label] = {"dist_A": round(best[0], 3), "atoms": f"{best[1]}-{best[2]}"}
    return res


def audit_3fold_trimer(chains_atoms, site_e129_list, site_d126_list):
    """Measure C3-axis radial distances and inter-chain distances at E129/D126 + bottleneck radius."""
    c3 = np.array([1.0, 1.0, 1.0]) / np.sqrt(3.0)
    e129_pts = []
    d126_pts = []
    for ch_idx, (atoms, (e_aa, e_pos), (d_aa, d_pos)) in enumerate(zip(chains_atoms, site_e129_list, site_d126_list)):
        ch_id = "ABC"[ch_idx]
        for a in atoms:
            if a["resi"] == e_pos and a["name"] in ("NZ", "OE1", "OE2", "NH1", "NH2"):
                r_perp = float(np.linalg.norm(a["xyz"] - np.dot(a["xyz"], c3) * c3))
                e129_pts.append((ch_id, f"{e_aa}{e_pos}.{a['name']}", a["xyz"], r_perp, e_aa in "KR"))
            if a["resi"] == d_pos and a["name"] in ("OD1", "OD2", "ND1", "NE2", "OE1"):
                r_perp = float(np.linalg.norm(a["xyz"] - np.dot(a["xyz"], c3) * c3))
                d126_pts.append((ch_id, f"{d_aa}{d_pos}.{a['name']}", a["xyz"], r_perp))

    # Inter-chain E129 interactions
    inter_e129 = []
    for i in range(len(e129_pts)):
        for j in range(i + 1, len(e129_pts)):
            if e129_pts[i][0] == e129_pts[j][0]:
                continue
            d = float(np.linalg.norm(e129_pts[i][2] - e129_pts[j][2]))
            kind = "repulsive_++" if (e129_pts[i][4] and e129_pts[j][4]) else (
                   "repulsive_--" if (not e129_pts[i][4] and not e129_pts[j][4]) else "attractive_+-")
            inter_e129.append((d, f"{e129_pts[i][0]}:{e129_pts[i][1]} <-> {e129_pts[j][0]}:{e129_pts[j][1]}", kind))
    inter_e129.sort()

    # Cross-chain severe clashes < 2.0 A
    clashes = 0
    for i in range(3):
        Xi = np.array([a["xyz"] for a in chains_atoms[i]])
        for j in range(i + 1, 3):
            Xj = np.array([a["xyz"] for a in chains_atoms[j]])
            d = np.linalg.norm(Xi[:, None, :] - Xj[None, :, :], axis=-1)
            clashes += int((d < 2.0).sum())

    # Minimum bottleneck radius along C3 axis z in [30, 56] A (heavy atom radius 1.7 A)
    all_xyz = np.vstack([np.array([a["xyz"] for a in ch]) for ch in chains_atoms])
    z_grid = np.linspace(30.0, 56.0, 261)
    min_r = 99.0
    min_z = 0.0
    for z in z_grid:
        pt = z * c3
        dists = np.linalg.norm(all_xyz - pt, axis=1) - 1.7
        r = float(dists.min())
        if r < min_r:
            min_r, min_z = r, float(z)

    return {
        "c3_bottleneck_radius_A": round(min_r, 2),
        "c3_bottleneck_z_A": round(min_z, 1),
        "interchain_clashes_lt_2.0A": clashes,
        "e129_min_interchain_pairs": [
            {"pair": p, "dist_A": round(d, 3), "type": k} for d, p, k in inter_e129[:6]
        ],
    }


def main():
    # --- PART A: Inspect Q10985, Q10986, I1BVW8, and variants ---
    ref_pblak = read_fasta_seq(os.path.join(DATA_DIR, "A0A162U993.fasta"))
    with open(os.path.join(BASE_DIR, "all_mucorales_expanded.json"), encoding="utf-8") as f:
        entries = {e["primaryAccession"]: e for e in json.load(f)["results"]}

    print("=== PART A: SPECIAL ACCESSIONS (Absidia spinosa Q10985/Q10986, I1BVW8, variants) ===")
    special = ["Q10985", "Q10986", "I1BVW8", "A0A9P6Y0L7", "A0A9P7C7C7", "A0A1C7NAT4", "A0A0B7N934", "A0A167L318", "A0ABR3B3D5"]
    s_c1_rmicr = entries["A0A2G4SSQ9"]["sequence"]["value"]
    s_c2_rmicr = entries["A0A2G4T6L1"]["sequence"]["value"]
    for acc in special:
        e = entries.get(acc)
        if not e:
            continue
        seq = e["sequence"]["value"]
        org = e["organism"]["scientificName"]
        a1, a2, pid1 = gotoh_align(ref_pblak, seq)
        _, _, pid2 = gotoh_align(s_c2_rmicr, seq)
        pmap = map_ref_positions(a1, a2)
        sdict = {k: f"{pmap[p][0]}{pmap[p][1]}" for k, p in [("E23",23),("R52",52),("E58",58),("H61",61),("D67",67),("E102",102),("D117",117),("D126",126),("E129",129),("Q136",136)]}
        print(f"  {acc:11s} | {org[:32]:32s} | len={len(seq):3d} | id_I={pid1:4.1f}% id_II={pid2:4.1f}% | {sdict}")
        if acc in ("Q10985", "Q10986"):
            print(f"    SEQ={seq}")

    # Exact numbering check for R. microsporus A0A2G4SSQ9 vs A0A2G4T6L1
    print("\n=== PART B: EXACT STRUCTURAL NUMBERING A0A2G4SSQ9 (Clade I) vs A0A2G4T6L1 (Clade II) ===")
    a1, a2, pid = gotoh_align(s_c1_rmicr, s_c2_rmicr)
    print(f"Pairwise identity A0A2G4SSQ9 vs A0A2G4T6L1: {pid:.1f}%")
    i1 = i2 = 0
    for c1, c2 in zip(a1, a2):
        if c1 != "-": i1 += 1
        if c2 != "-": i2 += 1
        if (48 <= i1 <= 72) or (48 <= i2 <= 72):
            tag = ""
            if i1 == 52: tag = "  <-- STRUCTURAL R52 SITE (Clade I Arg52 <-> Clade II His55!)"
            elif i1 == 67: tag = "  <-- STRUCTURAL D67 SITE (Clade I Asp67 <-> Clade II Asp70!)"
            elif i2 == 52: tag = "  <-- Clade II Lys52 (aligned to Clade I Ala49, NOT Arg52!)"
            p1 = i1 if c1 != "-" else 0
            p2 = i2 if c2 != "-" else 0
            print(f"  I:{c1}{p1:3d}  <->  II:{c2}{p2:3d}{tag}")

    # --- PART C: Build 4 Conspecific Pairs in 4ZJK Octahedral Frame ---
    p_4zjk = os.path.join(DATA_DIR, "4ZJK.pdb")
    atoms_4zjk = parse_pdb_atoms(p_4zjk, chain_filter="A")
    biomt = parse_biomt(p_4zjk)
    M1 = biomt[1]
    M22 = biomt[22]   # Exact antiparallel 2-fold partner
    M5 = biomt[5]     # Exact 3-fold partner 2
    M9 = biomt[9]     # Exact 3-fold partner 3

    # Verify M22^2 == I3
    M22_sq = M22[:, :3] @ M22[:, :3]
    print(f"\n4ZJK BIOMT 22 involution check ||R^2 - I|| = {np.linalg.norm(M22_sq - np.eye(3)):.2e} (confirms I-II === II-I by C2 symmetry)")

    seq_4zjk, resis_4zjk, ca_4zjk = get_ca_seq_map(atoms_4zjk)

    PAIRS = [
        ("Rmicr", "Rhizopus microsporus ATCC 52813", "A0A2G4SSQ9", "A0A2G4T6L1"),
        ("Mcirc", "Mucor circinelloides 1006PhL",    "S2KFA4",     "S2J7C4"),
        ("Lcory", "Lichtheimia corymbifera FSU9682", "A0A068SE08", "A0A068S5M1"),
        ("Srace", "Syncephalastrum racemosum",       "A0A1X2HDK2", "A0A1X2HJA9"),
    ]

    report = {"biomt_frame": "4ZJK_octahedral (dimer=BIOMT 1+22; 3fold=BIOMT 1+5+9)", "species": {}}

    for sp_code, sp_name, acc1, acc2 in PAIRS:
        print(f"\n==================== {sp_code}: {sp_name} ({acc1} / {acc2}) ====================")
        monomers = {}
        monomer_meta = {}
        for label, acc in [("I", acc1), ("II", acc2)]:
            af_path = os.path.join(AF_DIR, f"AF_{acc}.pdb")
            atoms_raw = parse_pdb_atoms(af_path)
            seq_af, resis_af, ca_af = get_ca_seq_map(atoms_raw)

            # Align to 4ZJK for Kabsch superposition (core helical CA pairs where AF pLDDT >= 75)
            aln_4, aln_af, _ = gotoh_align(seq_4zjk, seq_af)
            plddt_by_resi = {a["resi"]: a["bf"] for a in atoms_raw if a["name"] == "CA"}

            P_pts, Q_pts = [], []
            idx4 = idx_af = 0
            aligned_core_resis = []
            for c4, caf in zip(aln_4, aln_af):
                if c4 != "-": idx4 += 1
                if caf != "-": idx_af += 1
                if c4 != "-" and caf != "-":
                    r4 = resis_4zjk[idx4 - 1]
                    raf = resis_af[idx_af - 1]
                    if 12 <= r4 <= 168 and plddt_by_resi.get(raf, 0) >= 75.0:
                        P_pts.append(ca_af[raf])
                        Q_pts.append(ca_4zjk[r4])
                        aligned_core_resis.append(raf)
            P_pts = np.array(P_pts)
            Q_pts = np.array(Q_pts)
            R, t, rmsd = kabsch(P_pts, Q_pts)

            # Trim only low-confidence disordered N/C tails (keep contiguous high-confidence fold: pLDDT >= 70)
            hi_resis = [r for r in resis_af if plddt_by_resi[r] >= 70.0]
            r_min, r_max = min(hi_resis), max(hi_resis)
            atoms_core = [a for a in atoms_raw if r_min <= a["resi"] <= r_max]
            atoms_aligned = transform_atoms(atoms_core, R, t, new_chain="A")

            # Map Pblak reference sites onto this sequence
            a_pb, a_s, _ = gotoh_align(ref_pblak, seq_af)
            pmap_pb = map_ref_positions(a_pb, a_s)
            staple = audit_intrabundle_staple(atoms_aligned, pmap_pb)

            monomers[label] = atoms_aligned
            monomer_meta[label] = {
                "accession": acc,
                "full_len": len(seq_af),
                "core_resi_range": [r_min, r_max],
                "core_len": r_max - r_min + 1,
                "core_mean_plddt": round(float(np.mean([plddt_by_resi[r] for r in range(r_min, r_max + 1) if r in plddt_by_resi])), 2),
                "rmsd_to_4ZJK_CA_A": round(rmsd, 3),
                "n_superposed_CA": int(len(P_pts)),
                "sites_mapped": {k: f"{pmap_pb[p][0]}{pmap_pb[p][1]}" for k, p in [("R52",52),("D67",67),("E23",23),("E58",58),("H61",61),("E102",102),("V105",105),("D117",117),("D126",126),("E129",129),("Q136",136)]},
                "pmap_raw": {"D126": pmap_pb[126], "E129": pmap_pb[129]},
                "intrabundle_Q136_staple": staple,
            }
            print(f"  Monomer {label} ({acc}): core={r_min}..{r_max} ({r_max-r_min+1}/{len(seq_af)} aa), pLDDT={monomer_meta[label]['core_mean_plddt']}, RMSD_4ZJK={rmsd:.3f} A | staple={staple}")

        # Build 3 matched 2-fold dimers: I-I, II-II, I-II
        sp_out = {"name": sp_name, "monomers": {k: {kk: vv for kk, vv in v.items() if kk != "pmap_raw"} for k, v in monomer_meta.items()}, "dimers": {}, "trimers": {}}
        for dname, (cA, cB) in [("I_I", ("I", "I")), ("II_II", ("II", "II")), ("I_II", ("I", "II"))]:
            chA = transform_atoms(monomers[cA], M1[:, :3], M1[:, 3], new_chain="A")
            chB = transform_atoms(monomers[cB], M22[:, :3], M22[:, 3], new_chain="B")
            fname = f"{sp_code}_dimer_{dname}.pdb"
            fpath = os.path.join(OUT_PDB_DIR, fname)
            write_pdb(fpath, [chA, chB], remarks=[
                f"Conspecific Mucorales 2-fold antiparallel dimer ({sp_name}): Chain A={monomer_meta[cA]['accession']} (Clade {cA}), Chain B={monomer_meta[cB]['accession']} (Clade {cB})",
                f"Superposed onto 4ZJK octahedral frame (Chain A=BIOMT 1, Chain B=BIOMT 22); low-pLDDT (<70) terminal tails trimmed."
            ])
            audit = audit_dimer_interface(chA, chB)
            audit["pdb_path"] = fpath
            sp_out["dimers"][dname] = audit
            sb_str = ", ".join(f"{s['pair']}({s['dist_A']}A)" for s in audit["salt_bridges_le_5.5A"][:5])
            print(f"  Dimer {dname:5s}: contacts={audit['heavy_atom_pairs_le_4A']:3d}, res_pairs={audit['residue_pairs_le_4A']:2d}, clashes<2A={audit['severe_clashes_lt_2.0A']}, min_d={audit['min_heavy_dist_A']:.2f}A | SB: {sb_str}")

        # Build 4 matched 3-fold trimers: I-I-I, II-II-II, I-I-II, I-II-II
        for tname, trio in [("I_I_I", ("I","I","I")), ("II_II_II", ("II","II","II")), ("I_I_II", ("I","I","II")), ("I_II_II", ("I","II","II"))]:
            mats = [M1, M5, M9]
            chs = [transform_atoms(monomers[trio[k]], mats[k][:, :3], mats[k][:, 3], new_chain="ABC"[k]) for k in range(3)]
            fname = f"{sp_code}_3fold_{tname}.pdb"
            fpath = os.path.join(OUT_PDB_DIR, fname)
            write_pdb(fpath, chs, remarks=[
                f"Conspecific Mucorales 3-fold trimer ({sp_name}): A={trio[0]}, B={trio[1]}, C={trio[2]}",
                "Superposed onto 4ZJK octahedral frame (BIOMT 1, 5, 9; C3 axis along [1,1,1]/sqrt(3))."
            ])
            e_list = [monomer_meta[c]["pmap_raw"]["E129"] for c in trio]
            d_list = [monomer_meta[c]["pmap_raw"]["D126"] for c in trio]
            taudit = audit_3fold_trimer(chs, e_list, d_list)
            taudit["pdb_path"] = fpath
            sp_out["trimers"][tname] = taudit
            top_e = taudit["e129_min_interchain_pairs"][0] if taudit["e129_min_interchain_pairs"] else {}
            print(f"  3-fold {tname:8s}: R_min={taudit['c3_bottleneck_radius_A']:.2f}A @ z={taudit['c3_bottleneck_z_A']:.1f}A, clashes<2A={taudit['interchain_clashes_lt_2.0A']} | top E129={top_e}")

        report["species"][sp_code] = sp_out

    # Special explicit check on Rmicr Clade II B:Lys52 in II-II and I-II!
    print("\n=== SPECIAL CHECK: WHERE IS B:Lys52 IN Rmicr (A0A2G4T6L1) 2-FOLD INTERFACE? ===")
    for dname in ("II_II", "I_II"):
        p = report["species"]["Rmicr"]["dimers"][dname]["pdb_path"]
        atomsA = parse_pdb_atoms(p, "A")
        atomsB = parse_pdb_atoms(p, "B")
        # Find B:Lys52.NZ and A:Lys52.NZ (if II_II) and distance to opposite chain's Asp70 / Asp67
        for src_lbl, src_atoms, dst_lbl, dst_atoms in [("A", atomsA, "B", atomsB), ("B", atomsB, "A", atomsA)]:
            for a in src_atoms:
                if a["resi"] in (52, 55) and a["name"] in ("NZ", "NH1", "NH2", "NE2", "ND1", "CA"):
                    if a["name"] == "CA" and a["resn"] not in ("HIS", "LEU"):
                        continue
                    best_d = 99.0
                    best_b = ""
                    for b in dst_atoms:
                        if b["resi"] in (67, 70) and b["name"] in ("OD1", "OD2", "CA"):
                            dist = float(np.linalg.norm(a["xyz"] - b["xyz"]))
                            if dist < best_d:
                                best_d, best_b = dist, f"{dst_lbl}:{b['resn']}{b['resi']}.{b['name']}"
                    print(f"  {dname:5s} {src_lbl}:{a['resn']}{a['resi']}.{a['name']} -> closest D67/D70 = {best_b} ({best_d:.2f} A)")

    out_json = os.path.join(BASE_DIR, "conspecific_interface_audit_for_codex.json")
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(report, f, indent=2)
    print(f"\nSaved complete audit JSON: {out_json}")


if __name__ == "__main__":
    main()
