import sys, gemmi, math
# Re-check selected distances to the modelled FC Fe (same chain) for FTN positions of interest.
# Bruk: python3 -I fe_dist_check.py <datamappe>   (filene forventes som <datamappe>/<PDB-kode>/<pdb-kode>.cif.gz)
datamappe = sys.argv[1]
entries = {"7URH":"FTN-2 X-ray","8CU8":"FTN-2 cryoEM","7USN":"FTN-1 X-ray"}
pos = [22,57,58,60,61,103,104,105,106,107,108,118,127,128,130,135,136,139,154,158,162,167]
for pid, desc in entries.items():
    path = f"{datamappe}/{pid}/{pid.lower()}.cif.gz"
    st = gemmi.read_structure(path)
    st.setup_entities()
    m = st[0]
    print(f"== {pid} ({desc}) chains={[c.name for c in m][:6]}...")
    for ch in m:
        if ch.name not in ("A",): continue
        fes = []
        for r in ch:
            for a in r:
                if a.element.name == "Fe":
                    fes.append((r.name, r.seqid.num, a.name, a.pos, a.occ, a.b_iso))
        print(f" chain {ch.name}: Fe atoms: " + "; ".join(f"{n}{i}:{an} occ={o:.2f} B={b:.1f}" for n,i,an,p,o,b in fes))
        if not fes: continue
        for r in ch:
            if r.seqid.num not in pos or r.het_flag == 'H': continue
            best_all = (99, None); best_sc = (99, None); ca = None; best_carb = (99,None)
            for a in r:
                for (n,i,an,p,o,b) in fes:
                    d = a.pos.dist(p)
                    if d < best_all[0]: best_all = (d, a.name)
                    if a.name not in ("N","CA","C","O") and d < best_sc[0]: best_sc = (d, a.name)
                    if a.name in ("OE1","OE2","OD1","OD2","ND2","NE2") and d < best_carb[0]: best_carb = (d, a.name)
                    if a.name == "CA": 
                        dca = a.pos.dist(p)
                        ca = dca if ca is None else min(ca, dca)
            print(f"  {r.name}{r.seqid.num}: min-any={best_all[0]:.2f}({best_all[1]}) min-sidechain={best_sc[0]:.2f}({best_sc[1]}) CA-Fe={ca:.2f} polar-tip={best_carb[0]:.2f}({best_carb[1]})")
