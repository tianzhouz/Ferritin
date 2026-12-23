"""Er kjedene i 8CU8 numerisk identiske kopier? RMSD mot kjede A per region (kun lesing).
Bruk: python -I chain_identity.py <8cu8.cif.gz>"""
import sys
import numpy as np, gemmi
st = gemmi.read_structure(sys.argv[1]); m = st[0]
def coords(ch, lo, hi, only_ca=False):
    out = []
    for r in ch:
        if r.het_flag == 'A' and lo <= r.seqid.num <= hi:
            for a in r:
                if a.altloc in ('\0', 'A') and (a.name == 'CA' or not only_ca) and a.element.name != 'H':
                    out.append((r.seqid.num, a.name, np.array(a.pos.tolist())))
    return out
def kabsch(P, Q):
    Pc, Qc = P.mean(0), Q.mean(0)
    U, S, Vt = np.linalg.svd((P - Pc).T @ (Q - Qc)); d = np.sign(np.linalg.det(U @ Vt))
    R = (U @ np.diag([1, 1, d]) @ Vt).T
    return R, Pc, Qc
ref = m['A']
ca_ref = coords(ref, 1, 999, True)
res = {'alle CA': (1, 999, True), 'rest 100-110 (alle tungatomer)': (100, 110, False), 'rest 125-133 (trefold-ring; alle tungatomer)': (125, 133, False), 'rest 18-24 (Gln19/Glu23)': (18, 24, False)}
rows = []
fe_ref = [r for r in ref if r.name == 'FE'][0][0].pos
for ch in m:
    if ch.name == 'A':
        continue
    P = np.array([c[2] for c in ca_ref]); other = coords(ch, 1, 999, True)
    keys_ref = [(c[0], c[1]) for c in ca_ref]; d_o = {(c[0], c[1]): c[2] for c in other}
    pairs = [(k, c[2]) for k, c in zip(keys_ref, ca_ref) if k in d_o]
    P = np.array([p for _, p in pairs]); Q = np.array([d_o[k] for k, _ in pairs])
    R, Pc, Qc = kabsch(Q, P)   # Pc = snitt(andre kjede), Qc = snitt(ref)
    tr = lambda x: (x - Pc) @ R.T + Qc
    out = []
    for name, (lo, hi, ca) in res.items():
        A = {(c[0], c[1]): c[2] for c in coords(ref, lo, hi, ca)}
        B = {(c[0], c[1]): c[2] for c in coords(ch, lo, hi, ca)}
        ks = [k for k in A if k in B]
        out.append(np.sqrt(np.mean([np.sum((A[k] - tr(B[k])) ** 2) for k in ks])))
    fe_o = [r for r in ch if r.name == 'FE'][0][0].pos
    out.append(np.linalg.norm(np.array(fe_ref.tolist()) - tr(np.array(fe_o.tolist()))))
    rows.append((ch.name, out))
arr = np.array([o for _, o in rows])
print("RMSD mot kjede A etter CA-superponering (Å): min / median / maks over 23 kjeder")
for i, n in enumerate(list(res) + ['Fe-posisjon']):
    print(f"  {n:48s} {arr[:, i].min():.3f} / {np.median(arr[:, i]):.3f} / {arr[:, i].max():.3f}")
big = sorted(rows, key=lambda t: -t[1][2])[:3]
print("kjeder med størst avvik i trefold-ringen 125-133:", [(c, round(o[2], 2)) for c, o in big])
