# Ferritin pore geometry and a second ferritin subunit family in Mucorales: preliminary computational analyses

**Status: preliminary, not peer reviewed, not a thesis.** Most of the code and analyses in this repository were generated with AI tools (OpenAI Codex/GPT, Google Gemini, Anthropic Claude). Only the items marked **Reproduced** below were independently re-run and checked; everything marked **Not independently reproduced** should be treated as unverified. Several earlier results were removed because they did not hold up (see the last section).


## AI contributions

OpenAI GPT/Codex, Google Gemini, and Anthropic Claude contributed to the development and review of this project. The existing records identify Gemini as the generator of the sequence and phylogenetic summary. GPT/Codex prepared the repository upload and this attribution. The available records do not establish a complete, reliable division of the scientific and coding work among the three tools; the verification status of each result is reported below.

## What this is about

Ferritin is a 24-subunit iron-storage cage. Fe(II) is thought to enter through the 3-fold channels, whose negatively charged residues attract cations. Mucorales (basal fungi that cause mucormycosis) are among the few fungi that keep ferritin, and their ferritins have no experimental structure. This repository holds exploratory analyses of (i) pore geometry and electrostatics of ferritin channels, and (ii) a second, non-catalytic ferritin subunit family found alongside the catalytic one in Mucorales.

## Findings, and how far they can be trusted

**1. Two ferritin subunit families in Mucorales.** *Clade I* keeps the ferroxidase centre (E23, E58, H61, E102, Q136); *Clade II* has lost it (H61 lost in all sequences, Gln136 replaced by Lys/Arg) and carries charge-inverted 3-fold pore residues (D126 to His/Gln, E129 to Lys). A UniProt search found 45 canonical sequences (28 Clade I, 17 Clade II), with both families present in 15 strains from 7 genera and 4 families (`data/mucorales/`). In the public RNA-seq data GSE89305 (*Rhizopus microsporus* ATCC 52813, six libraries) both genes are detected, with Clade II at roughly 4% of the combined ferritin counts (read counts 7-16, low). *Not independently reproduced.*

**2. Whether the two families co-assemble is NOT verified.** The analogy to vertebrate H and L chains is only a hypothesis. An earlier biochemical report (Carrano et al. 1996, FEBS Lett 390:261-264) purified a two-subunit ferritin from *Absidia spinosa* and interpreted it as a bacterioferritin; its relationship to the families described here has not been examined. No co-expression or co-purification experiment has been done.

**3. Interface energies do not support a preference for mixed assemblies.** For four species (*R. microsporus*, *Mucor circinelloides*, *Lichtheimia corymbifera*, *Syncephalastrum racemosum*), matched conspecific dimers (I/I, II/II, I/II) were built from AlphaFold monomers placed on the human H-ferritin (4ZJK) two-fold frame, minimised with C-alpha restraints, and scored as E(dimer) - E(chain A) - E(chain B) (OpenMM, amber14, OBC2 implicit solvent, 1.5 nm cutoff, two replicates). **Reproduced** (our own scripts, raw results in `data/interface/`).

| Species | I/I | I/II | II/II |
|:--|:-:|:-:|:-:|
| *R. microsporus* | -79.7 | -65.2 | -51.1 |
| *M. circinelloides* | -91.0 | -49.4 | -31.3 |
| *L. corymbifera* | -93.8 | -71.9 | -53.1 |
| *S. racemosum* | -78.5 | -72.3 | -65.1 |

(kcal/mol, mean of two replicates; more negative = more favourable.) In all four species the order is the same: Clade I homodimer, then mixed dimer, then Clade II homodimer. The mixed dimer is weaker than the Clade I homodimer, so these numbers give **no support for preferential hetero-assembly**; they only suggest that Clade II subunits would pair with Clade I rather than with themselves. Replicates differ by 0.2-10.6 kcal/mol, so the resolution is about +/-5 kcal/mol and the *S. racemosum* differences are within noise. These are local, entropy-free interaction energies of unrelaxed rigid placements, not binding free energies. Single-replicate 3-fold trimer results were inconsistent (the *M. circinelloides* II/II/II trimer failed to relax) and are not interpreted. A rigid-contact pre-screen (buried area, salt bridges, clashes) in `data/interface/` agrees only loosely.

**4. Pore geometry of FTN-2.** The 3-fold and 4-fold pore radius profiles and bottlenecks of *C. elegans* FTN-2 (PDB 7URH) and 8CU8 are reproducible from the RCSB files (14 mouths each; all values identical on re-run). **Reproduced.** The scanner is a custom fixed-axis probe-clearance method (not HOLE or CAVER); see `scripts/pores/usage_notes_zh.txt`.

**5. Electrostatics (APBS 3.5.0).** Reported 3-fold axis minima: FTN-2 -103.0, human H-ferritin -37.1, *Phycomyces* -43.6, *Rhizopus* -44.1 kBT/e. **Not independently reproduced.** Settings: linearised PB, solvent dielectric 78.54, protein dielectric 2.0, 0.15 M monovalent salt, 298.15 K, PARSE charges, `--noopt --nodebump`, 0.375 A focused grid. Values at narrow pore sites depend strongly on grid and dielectric choices.

**6. Known problem with the AlphaFold-assembled cages.** The *Phycomyces* 24-mer, built by superposing the AlphaFold monomer on the 4ZJK octahedral frame, has 684 inter-chain steric clashes (ChimeraX `clashes`) against 0 in the crystal-derived 4ZJK and 7URH cages. All clashes involve 14 residues (mainly Arg59, Gln164/165, Arg52, Gln63) and none involve the 3-fold pore-lining residues 117, 121, 126 or 129, but the 4-fold channel and the two-fold dimer interface are affected. **Reproduced** (`data/verification/`).

## Verification status

| Item | Status |
|:--|:--|
| FTN-2 (7URH) and 8CU8 pore bottlenecks and radius profiles | Reproduced (identical on re-run) |
| AlphaFold monomer vs crystal RMSD (0.60/0.65 A vs 4ZJK; 0.48/0.64 A vs 7URH) | Reproduced (Biopython and ChimeraX agree) |
| Clash count of AlphaFold-assembled cage | Reproduced |
| Pan-Mucorales co-retention figure and conspecific *M. circinelloides* dimer figure | Reproduced (PNGs byte-identical from scripts) |
| Interface pre-screen and interface energies | Reproduced (own scripts; coarse) |
| APBS potentials | Not independently reproduced |
| Alignment and tree (custom progressive aligner, Kimura distance, NJ, 100 bootstraps; **not MAFFT**) | Not independently reproduced |
| Clade I/II sequence statistics, 24-mer assembly, noTail models | Not independently reproduced |
| RNA-seq counts | Series exists (verified); counts not repeated |
| Ferroxidase-centre analysis (`scripts/exploratory/`) | Exploratory; contains unvalidated heuristics |

## Repository layout

- `scripts/`: analysis scripts, grouped by task (`pores`, `apbs`, `evolution`, `assembly`, `mucorales`, `interface`, `verification`, `exploratory`).
- `data/`: structures (`structures/crystal`, `structures/alphafold`, `structures/alphafold_pairs`), pore profiles, APBS summaries, sequences and tree, Mucorales tables, conspecific assemblies (28 PDB files), interface results, verification logs.
- `figures/`: figures produced by the scripts above.

## Reproducing

Python 3.12 with numpy, scipy, biopython, matplotlib, pillow, openmm and pdbfixer; APBS 3.5.0 and PDB2PQR for the electrostatics; ChimeraX 1.12 for the clash check. **The scripts contain hard-coded absolute paths from the original machine and must be edited before use.** The 24-mer coordinate files are not included (regenerate them with `scripts/assembly/generate_deliverables.py` and `scripts/mucorales/build_conspecific_assemblies.py`).

## Data sources and licences

Structures from the RCSB Protein Data Bank; predicted models from the AlphaFold Protein Structure Database (CC BY 4.0); sequences from UniProt (CC BY 4.0); expression data from NCBI GEO series GSE89305 (Lastovetsky et al. 2016, PNAS 113:15102-15107, doi:10.1073/pnas.1615148113). No licence has been chosen yet for the code in this repository.

## Removed because they did not hold up

- Ligand docking ("molecular cork") results: the scoring function was a hand-written toy electrostatic score with fixed charges, so the ranking only reflected ligand net charge.
- A chimeric Clade I/Clade II heterodimer model and its contact statistics: the construction scripts are incomplete and the model mixes two species.
- Molecular dynamics and DFT/Mossbauer predictions: never run.

