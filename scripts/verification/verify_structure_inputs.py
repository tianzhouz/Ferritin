"""Independent check of the structure inputs: (1) AlphaFold pLDDT / tail, (2) AF monomer vs crystal superposition,
(3) geometry of the assembled 24-mers (radial distances, inter-chain clashes). Biopython + numpy only."""
import warnings
from pathlib import Path
import numpy as np
from Bio.PDB import PDBParser, NeighborSearch
from Bio.PDB.Polypeptide import is_aa
from Bio.PDB.qcprot import QCPSuperimposer
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.SeqUtils import seq1

warnings.filterwarnings("ignore")
G = Path(r"C:\Users\realm\.gemini\antigravity\brain\95d0e784-a977-49e4-9679-a3cd1f5ea3f2\scratch\data")
P = Path(r"C:\Users\realm\.gemini\antigravity\scratch\Honours_Ferritin_Pipeline\structures_24mer")
parser = PDBParser(QUIET=True)

def residues(chain):
    return [r for r in chain if is_aa(r, standard=True) and "CA" in r]

def seq_of(res):
    return "".join(seq1(r.get_resname()) for r in res)

def superpose(mob_res, ref_res, plddt_min=None):
    al = PairwiseAligner(mode="global", substitution_matrix=substitution_matrices.load("BLOSUM62"),
                         open_gap_score=-10, extend_gap_score=-0.5)
    aln = al.align(seq_of(mob_res), seq_of(ref_res))[0]
    pairs = []
    for (a0, a1), (b0, b1) in zip(*aln.aligned):
        for k in range(a1 - a0):
            m, r = mob_res[a0 + k], ref_res[b0 + k]
            if plddt_min is None or m["CA"].get_bfactor() >= plddt_min:
                pairs.append((m["CA"].coord, r["CA"].coord))
    M = np.array([p[0] for p in pairs]); R = np.array([p[1] for p in pairs])
    sup = QCPSuperimposer(); sup.set(R, M); sup.run()
    rms_all = float(sup.get_rms())
    # core: iterative 2 A outlier rejection
    keep = np.ones(len(M), bool)
    for _ in range(5):
        s = QCPSuperimposer(); s.set(R[keep], M[keep]); s.run()
        rot, tran = s.get_rotran()
        d = np.linalg.norm(M @ rot + tran - R, axis=1)
        newkeep = d < 2.0
        if newkeep.sum() == keep.sum():
            break
        keep = newkeep
    s = QCPSuperimposer(); s.set(R[keep], M[keep]); s.run()
    return len(pairs), rms_all, int(keep.sum()), float(s.get_rms())

print("=== 1. AlphaFold model A0A162U993: pLDDT (B-factor column) ===")
af = parser.get_structure("af", str(G / "AF_A0A162U993.pdb"))[0]["A"]
res = residues(af)
pl = np.array([r["CA"].get_bfactor() for r in res]); nums = np.array([r.id[1] for r in res])
print(f"residues {len(res)}; 1-165 mean pLDDT {pl[nums<=165].mean():.1f}; 166-end mean {pl[nums>165].mean():.1f} (range {pl[nums>165].min():.0f}-{pl[nums>165].max():.0f})")
r180 = [r for r in res if r.id[1] == 180]
if r180:
    print("residue 180:", r180[0].get_resname(), "pLDDT", r180[0]["CA"].get_bfactor())

print("\n=== 2. AF monomer (1-165) superposed on crystal chain A (sequence-aligned CA) ===")
af165 = [r for r in res if r.id[1] <= 165]
for name, fn in (("4ZJK (human H)", "4ZJK.pdb"), ("7URH (C. elegans FTN-2)", "7URH.pdb")):
    st = parser.get_structure("x", str(G / fn))[0]
    ch = st["A"]; rr = residues(ch)
    n, rms, nk, rmsc = superpose(af165, rr, plddt_min=75)
    print(f"{name}: aligned CA pairs {n}, RMSD(all) {rms:.2f} A; core after 2 A outlier rejection {nk} pairs, RMSD {rmsc:.2f} A")

print("\n=== 3. Assembled 24-mers: symmetry and clashes ===")
for fn in ("Pblak_A0A162U993_noTail_24mer.pdb", "HuHF_P02794_4ZJK_24mer.pdb", "CeFTN2_Q9TYS3_7URH_24mer.pdb"):
    m = parser.get_structure("a", str(P / fn))[0]
    chains = list(m)
    cents = np.array([np.mean([a.coord for a in ch.get_atoms() if a.get_id() == "CA"], axis=0) for ch in chains])
    c0 = cents.mean(axis=0); rad = np.linalg.norm(cents - c0, axis=1)
    atoms = [a for a in m.get_atoms() if a.element != "H"]
    ns = NeighborSearch(atoms)
    clash = sum(1 for a, b in ns.search_all(2.0) if a.get_parent().get_parent().id != b.get_parent().get_parent().id)
    print(f"{fn}: chains {len(chains)}, radial distance of subunit centroids {rad.mean():.1f} +/- {rad.std():.2f} A, inter-chain atom pairs < 2.0 A: {clash}")
