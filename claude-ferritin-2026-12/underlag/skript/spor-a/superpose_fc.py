"""Superponer FC-omgivelser (7URH A, 7USN A, 3AJO A) og sammenlign posisjoner (kun lesing).
Bruk: python -I superpose_fc.py <7urh.cif.gz> <7usn.cif.gz> <3ajo.cif.gz> <8cu8.cif.gz>
"""
import sys, math
import numpy as np, gemmi

def chain_data(path, ch, off, metal):
    st = gemmi.read_structure(path); st.setup_entities(); m = st[0]
    c = m[ch]
    ca = {}
    for r in c:
        if r.het_flag == 'A':
            a = r.find_atom('CA', '*')
            if a: ca[r.seqid.num - off] = np.array(a.pos.tolist())
    mets = [(r.seqid.num, np.array(r[0].pos.tolist())) for r in c if r.name == metal]
    wat = [(r.seqid.num, np.array(r[0].pos.tolist())) for r in c if r.name == 'HOH']
    res = {r.seqid.num - off: r for r in c if r.het_flag == 'A'}
    return ca, mets, wat, res

def kabsch(P, Q):
    Pc, Qc = P.mean(0), Q.mean(0)
    U, S, Vt = np.linalg.svd((P - Pc).T @ (Q - Qc))
    d = np.sign(np.linalg.det(U @ Vt)); D = np.diag([1, 1, d])
    R = (U @ D @ Vt).T
    return R, Pc, Qc

p7, u7, a3, c8 = sys.argv[1:5]
ca_r, fe_r, w_r, res_r = chain_data(p7, 'A', 0, 'FE')
ca_n, fe_n, w_n, res_n = chain_data(u7, 'A', 0, 'FE')
ca_h, mg_h, w_h, res_h = chain_data(a3, 'A', 4, 'MG')
fe0 = fe_r[0][1]
# FC-naere rester (CA innen 14 A av Fe i 7URH), felles i alle tre
near = [n for n, p in ca_r.items() if np.linalg.norm(p - fe0) < 14 and n in ca_n and n in ca_h]
print(f"{len(near)} CA-par brukt (CA innen 14 A av Fe i 7URH A)")
def sup(ca_a, ca_b):
    P = np.array([ca_b[n] for n in near]); Q = np.array([ca_a[n] for n in near])
    R, Pc, Qc = kabsch(P, Q)       # R @ (p - Pc) + Qc -> a-rammen
    rms = math.sqrt(np.mean(np.sum((((P - Pc) @ R.T) + Qc - Q) ** 2, axis=1)))
    return (lambda x: (x - Pc) @ R.T + Qc), rms
t_n, rms_n = sup(ca_r, ca_n)
t_h, rms_h = sup(ca_r, ca_h)
print(f"CA-RMSD ved superponering: 7USN->7URH {rms_n:.2f} A; 3AJO->7URH {rms_h:.2f} A")
nd2 = np.array(res_r[106].find_atom('ND2', '*').pos.tolist()); od1 = np.array(res_r[106].find_atom('OD1', '*').pos.tolist())
print(f"7URH A: Fe-posisjon; ND2 {np.linalg.norm(nd2 - fe0):.2f}; OD1 {np.linalg.norm(od1 - fe0):.2f}")
# FTN-1 Fe og Asn106 i 7URH-ramme
fe_n_t = t_n(fe_n[0][1]); print(f"7USN A: Fe-forskyvning mot 7URH-Fe {np.linalg.norm(fe_n_t - fe0):.2f} A")
nd2_n = t_n(np.array(res_n[106].find_atom('ND2', '*').pos.tolist())); od1_n = t_n(np.array(res_n[106].find_atom('OD1', '*').pos.tolist()))
print(f"   7USN Asn106 ND2 vs 7URH ND2: {np.linalg.norm(nd2_n - nd2):.2f} A; OD1 vs OD1: {np.linalg.norm(od1_n - od1):.2f} A; 7USN ND2 vs 7URH OD1: {np.linalg.norm(nd2_n - od1):.2f} A; 7USN OD1 vs 7URH ND2: {np.linalg.norm(od1_n - nd2):.2f} A")
# HuHF Mg og vann
for num, mg in mg_h:
    mt = t_h(mg)
    if np.linalg.norm(mt - fe0) < 4:
        print(f"3AJO Mg A{num}: avstand til 7URH-Fe {np.linalg.norm(mt - fe0):.2f} A")
        for wn, wp in w_h:
            wt = t_h(wp)
            d_nd2, d_od1, d_mg = np.linalg.norm(wt - nd2), np.linalg.norm(wt - od1), np.linalg.norm(wt - mt)
            if d_nd2 < 2.0 or d_mg < 2.7:
                print(f"   3AJO HOH{wn}: til Mg {d_mg:.2f}; til 7URH ND2 {d_nd2:.2f}; til 7URH OD1 {d_od1:.2f}")
vg = np.array(res_h[106].find_atom('CG1', '*').pos.tolist()); vg2 = np.array(res_h[106].find_atom('CG2', '*').pos.tolist())
print(f"3AJO Val110 CG1/CG2 i 7URH-ramme: avstand til 7URH ND2 {np.linalg.norm(t_h(vg) - nd2):.2f}/{np.linalg.norm(t_h(vg2) - nd2):.2f}; til 7URH OD1 {np.linalg.norm(t_h(vg) - od1):.2f}/{np.linalg.norm(t_h(vg2) - od1):.2f}")
# 8CU8 chi1 for begge altlocs
st = gemmi.read_structure(c8); r = [x for x in st[0]['A'] if x.seqid.num == 106][0]
for alt in ('A', 'B'):
    P = {a.name: a.pos for a in r if a.altloc in ('\0', alt)}
    chi1 = math.degrees(gemmi.calculate_dihedral(P['N'], P['CA'], P['CB'], P['CG']))
    chi2 = math.degrees(gemmi.calculate_dihedral(P['CA'], P['CB'], P['CG'], P['OD1']))
    print(f"8CU8 A Asn106 altloc {alt}: chi1 {chi1:.0f}, chi2 {chi2:.0f}")
