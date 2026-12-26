# Ferritin threefold channels

Research scripts for comparing the geometry of C. elegans FTN-1 and FTN-2 with human H ferritin. These calculations estimate static steric clearance. They do not measure ion flux or oxidation rates.

## Reproduce the five-structure analysis

Use Python 3.12 in a fresh environment. Run from scripts/ftn3. Install with python -m pip install -r requirements.txt. Create work/ and place the five unmodified RCSB legacy PDB files there, named 7USN.pdb, 7URH.pdb, 8CU8.pdb, 3AJO.pdb and 7A6A.pdb. Download from https://files.rcsb.org/download/7USN.pdb with the corresponding IDs. Run python run.py. Use a fresh copy for a new run. The runner refuses to overwrite assembled structures.

- ferritin_pores.py builds assembly 1 and estimates symmetry axes. The 40 C3 rows in outputs/FTN-3fold/channels.csv use protein heavy atoms and retain signed clearance. The separate historical 0.01 Å grid diagnostic is omitted.
- path.py searches within 3 Å of each axis from 35 to 60 Å, stepping forward at 0.25 and 0.125 Å and checking line segments. This gives candidate paths, without a global optimality guarantee. Review differences above 0.05 Å, especially 7USN C3_03. Results and coordinates are in outputs/FTN-path.
- humap.py checks structural correspondence with CE and rigid fitting. fullseq.py compares full SEQRES sequences in both directions. Use seqres.csv for sequence mapping. The pass_check column in mapping.csv uses resolved residues only and can disagree due to gaps. ringcheck.py measures residue positions. The human reference positions are 118, 122, 131, 134 and 135.
- stageCcore.py compares the internal bottleneck with a straight extension from 60 to 65 Å. See outputs/FTN-stageC/core. Eight channels per cage are repeated observations. 7A6A is a K86Q control.

## Optional tools and inputs

These scripts are separate from run.py. Their external jobs were not rerun during packaging.

- fetch.ps1 queries public RCSB GraphQL metadata for candidates.csv using PowerShell 7. Use a fresh work/seqC directory. Run scan719.py then dedup.py. The archived candidate list is not a census. A single protein entity and 24 copies are initial filters. Verify reference motifs HTDET, HENQE and HGDEE before interpreting results. Sequence matches alone do not establish a functional pore.
- pb.py takes a work/verifyID folder, --out work/pbID, --ph 6.2, --apbs pointing to APBS and --pdb2pqr pointing to a Python interpreter with pdb2pqr installed. auditpb.py reads completed APBS grids in work/pbID, eps4ID, focusID and standardID under work/. The latter three are optional existing runs with protein dielectric 4, a local grid for C3_01, and default charge states respectively.
- verifyhole.py needs HOLE_EXE set to the absolute HOLE executable path and work/hole2/rad/bondi.rad from https://github.com/osmart/hole2. compare.py expects previously downloaded MOLE JSON profiles in outputs/MOLE验证/ named ID_retry_result.json and ID_length_result.json. It reads HOLE outputs in the 第三轮 subdirectory. No external job IDs or uploads are included.
