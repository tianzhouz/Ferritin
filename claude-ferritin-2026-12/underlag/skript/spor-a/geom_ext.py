"""Radiell geometri, symmetriakser og grov statisk stisok (Fe-sete -> hulrom; trefoldskanalens indre utgang -> Fe-sete).

Bruk: python3 -I geom_path.py <cif.gz> <offset: 0 FTN | 4 HuHF> <alt: A|B> [h=0.6]
Alt-argumentet velger hvilken altloc som brukes som hindring (rester uten altloc brukes alltid).
Alt er statisk, uten hydrogener, med standard vdW-radier (C 1.70, N 1.55, O 1.52, S 1.80): kun kvalitativt.
"""
import sys
import math
import collections
import numpy as np
import gemmi
from scipy.spatial import cKDTree
from scipy import ndimage
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra

RAD = {'C': 1.70, 'N': 1.55, 'O': 1.52, 'S': 1.80}


def kabsch(P, Q):
    Pc, Qc = P - P.mean(0), Q - Q.mean(0)
    U, S, Vt = np.linalg.svd(Pc.T @ Qc)
    d = np.sign(np.linalg.det(U @ Vt))
    D = np.diag([1, 1, d])
    return (U @ D @ Vt).T   # R slik at R @ p ~ q


def axis_of(R):
    w, v = np.linalg.eig(R)
    i = np.argmin(abs(w - 1))
    n = np.real(v[:, i])
    return n / np.linalg.norm(n)


def main() -> None:
    path, off, alt = sys.argv[1], int(sys.argv[2]), sys.argv[3]
    h = float(sys.argv[4]) if len(sys.argv) > 4 else 0.6
    st = gemmi.read_structure(path)
    st.setup_entities()
    model = st[0]
    bio = gemmi.make_assembly(st.assemblies[0], model, gemmi.HowToNameCopiedChain.AddNumber) if st.assemblies else model
    chains = [ch for ch in bio if any(r.het_flag == 'A' for r in ch)]
    names = [ch.name for ch in chains]
    ok = lambda a: a.altloc in ('\0', alt)
    ca, atoms = [], []
    metals = []
    for ci, ch in enumerate(chains):
        cc = []
        for r in ch:
            if r.het_flag == 'A':
                for a in r:
                    if not ok(a):
                        continue
                    if a.name == 'CA':
                        cc.append(a.pos.tolist())
                    el = a.element.name
                    if el in RAD:
                        atoms.append((a.pos.x, a.pos.y, a.pos.z, RAD[el], ci, r.name, r.seqid.num, a.name))
            elif r.name in ('FE', 'MG'):
                metals.append((ci, r.name, r.seqid.num, np.array(r[0].pos.tolist())))
        ca.append(np.array(cc))
    nres = {len(c) for c in ca}
    print(f"== {st.name} alt={alt}: {len(chains)} kjeder i 24-mer-modell (navn: {names[:6]}...), CA-antall per kjede {nres}")
    xyz = np.array([a[:3] for a in atoms])
    rad = np.array([a[3] for a in atoms])
    meta = [(a[4], a[5], a[6], a[7]) for a in atoms]
    c0 = np.mean([c.mean(0) for c in ca], axis=0)
    r_in_min = np.min(np.linalg.norm(xyz - c0, axis=1))
    print(f"   hulromssenter (CA-snitt) = {np.round(c0, 1)}; min avstand protein-atom til senter {r_in_min:.1f} A; maks {np.max(np.linalg.norm(xyz - c0, axis=1)):.1f} A")

    # valg av analysekjede: foerste kjede med metall ved Glu23-ligand
    def res_atom(ci, num, an):
        for r in chains[ci]:
            if r.het_flag == 'A' and r.seqid.num == num:
                for a in r:
                    if a.name == an and ok(a):
                        return np.array(a.pos.tolist())
        return None
    ix, fe = None, None
    for ci, nm, rn, p in metals:
        for an in ('OE1', 'OE2'):
            q = res_atom(ci, 23 + off, an)
            if q is not None and np.linalg.norm(q - p) < 2.5:
                ix, fe = ci, p
                break
        if ix is not None:
            break
    print(f"   analysekjede idx {ix} ({names[ix]}); metall-posisjon {np.round(fe, 1)}")

    # symmetriakser relativt til ix
    cent = [c.mean(0) for c in ca]
    best3, best4 = None, None
    for iy in range(len(chains)):
        if iy == ix or len(ca[iy]) != len(ca[ix]):
            continue
        R = kabsch(ca[ix], ca[iy])
        cosang = (np.trace(R) - 1) / 2
        dcen = np.linalg.norm(cent[iy] - cent[ix])
        if abs(cosang + 0.5) < 0.1 and (best3 is None or dcen < best3[0]):
            best3 = (dcen, axis_of(R), iy)
        if abs(cosang) < 0.1 and (best4 is None or dcen < best4[0]):
            best4 = (dcen, axis_of(R), iy)
    n3, n4 = best3[1], best4[1]
    if np.dot(cent[ix] - c0, n3) < 0:
        n3 = -n3
    if np.dot(cent[ix] - c0, n4) < 0:
        n4 = -n4
    print(f"   3-fold-partner kjede idx {best3[2]} (avstand {best3[0]:.1f}); 4-fold-partner idx {best4[2]} (avstand {best4[0]:.1f}); vinkel mellom aksene {math.degrees(math.acos(np.dot(n3, n4))):.1f} grader")

    def coords(p):
        v = p - c0
        z3, z4 = float(v @ n3), float(v @ n4)
        d3 = float(np.linalg.norm(v - z3 * n3))
        d4 = float(np.linalg.norm(v - z4 * n4))
        return f"r={np.linalg.norm(v):5.1f} z3={z3:5.1f} d3={d3:5.1f} z4={z4:5.1f} d4={d4:5.1f}"
    print(f"   FC-metall: {coords(fe)}")
    for lab, num, an in [('Glu23 OE1', 23, 'OE1'), ('Glu58 OE2', 58, 'OE2'), ('Glu103 OE1', 103, 'OE1'), ('Asn106 CB', 106, 'CB'), ('Asn106 CG', 106, 'CG'),
                         ('Asn106 OD1', 106, 'OD1'), ('Asn106 ND2', 106, 'ND2'), ('Glu60 CD', 60, 'CD'), ('Gly60 CA', 60, 'CA'), ('Glu130 CD', 130, 'CD'), ('Asp127 CG', 127, 'CG'), ('Lys104 NZ', 104, 'NZ')]:
        p = res_atom(ix, num + off, an)
        if p is not None:
            print(f"   {lab:11s}: {coords(p)}  | avst. til Fe {np.linalg.norm(p - fe):.1f}")
    cb, cg = res_atom(ix, 106 + off, 'CB'), res_atom(ix, 106 + off, 'CG')
    od, nd = res_atom(ix, 106 + off, 'OD1'), res_atom(ix, 106 + off, 'ND2')
    if cb is not None and od is not None:
        sc = (od + nd) / 2 - cb
        sc /= np.linalg.norm(sc)
        er = (cb - c0) / np.linalg.norm(cb - c0)
        print(f"   Asn106 sidekjede (CB->amid-midtpunkt): vinkel mot innover-radial {math.degrees(math.acos(np.dot(sc, -er))):.0f} grader (0 = rett mot hulrommet); mot Fe-retning {math.degrees(math.acos(np.dot(sc, (fe - cb) / np.linalg.norm(fe - cb)))):.0f} grader; avst. CB-Fe {np.linalg.norm(fe - cb):.1f}")

    tree = cKDTree(xyz)

    def clearance(P):
        d, i = tree.query(P, k=8)
        return np.min(d - rad[i], axis=1)

    # kanalprofil langs 3-fold og 4-fold
    for nm, nn in (('3-fold', n3), ('4-fold', n4)):
        zs = np.arange(r_in_min - 4, r_in_min + 40, 0.5)
        pts = c0 + zs[:, None] * nn
        cl = clearance(pts)
        # indre munning: foerste z der klaring < 2.0 (fra hulrommet og utover); trangeste punkt
        inside = np.where(cl < 2.0)[0]
        zin = zs[inside[0]] if len(inside) else float('nan')
        imin = np.argmin(np.where(zs > zin, cl, 99)) if len(inside) else 0
        print(f"   {nm}-aksens klaringsprofil: indre munning z~{zin:.1f}; trangeste klaring {cl[imin]:.2f} A ved z={zs[imin]:.1f}; klaring ved z=" + ', '.join(f"{z:.0f}:{c:.1f}" for z, c in list(zip(zs, cl))[::8]))
        if nm == '3-fold':
            z_in3 = zin
    E3 = c0 + (z_in3 - 2.0) * n3
    print(f"   3-fold indre utgangspunkt E3 (2 A inn i hulrommet): {coords(E3)}; avstand E3-Fe {np.linalg.norm(E3 - fe):.1f} A")

    # grid rundt Fe, E3 og hulromspunkt langs Fe-radial
    rad_dir = (fe - c0) / np.linalg.norm(fe - c0)
    Pcav = c0 + (r_in_min - 1.0) * rad_dir
    allp = np.array([fe, E3, Pcav, c0 + 75.0 * rad_dir])
    lo, hi = allp.min(0) - 12, allp.max(0) + 12
    shape = np.ceil((hi - lo) / h).astype(int)
    print(f"   grid {shape} (h={h}) = {np.prod(shape) / 1e6:.2f} M punkter")
    gx = [lo[i] + h * np.arange(shape[i]) for i in range(3)]
    G = np.stack(np.meshgrid(*gx, indexing='ij'), -1).reshape(-1, 3)
    clr = np.empty(len(G))
    for s in range(0, len(G), 400000):
        clr[s:s + 400000] = clearance(G[s:s + 400000])
    rc = np.linalg.norm(G - c0, axis=1)
    clr3, rc3 = clr.reshape(shape), rc.reshape(shape)
    near_fe = (np.linalg.norm(G - fe, axis=1) < 3.5).reshape(shape)
    near_E3 = (np.linalg.norm(G - E3, axis=1) < 3.5).reshape(shape)
    cav = (rc3 <= r_in_min - 1.0) & (rc3 >= r_in_min - 8)
    st3 = np.ones((3, 3, 3))

    def bottleneck(startmask, targetmask):
        lastok = None
        for rp in np.arange(0.0, 3.01, 0.05):
            m = clr3 >= rp
            lab, n = ndimage.label(m, structure=st3)
            ls = set(np.unique(lab[startmask & m])) - {0}
            lt = set(np.unique(lab[targetmask & m])) - {0}
            if ls & lt:
                lastok = rp
            else:
                break
        return lastok
    for d_start in (2.5, 3.5, 5.0):
        nf = np.linalg.norm(G - fe, axis=1).reshape(shape) < d_start
        print(f"   FLASKEHALS Fe(<{d_start} A fra Fe) -> hulrom: sondradius {bottleneck(nf, cav)}")
    for d_start in (3.5, 5.0):
        nf = np.linalg.norm(G - fe, axis=1).reshape(shape) < d_start
        print(f"   FLASKEHALS E3 (<3.5 A) -> Fe(<{d_start} A): sondradius {bottleneck(near_E3, nf)}")

    # sti: Dijkstra paa tilgjengelige punkter ved sondradius = flaskehals - 0.05
    def path_between(startmask, targetmask, rp, label):
        m = clr3 >= rp
        lab, n = ndimage.label(m, structure=st3)
        ls = set(np.unique(lab[startmask & m])) - {0}
        lt = set(np.unique(lab[targetmask & m])) - {0}
        comp = list(ls & lt)
        if not comp:
            print(f"   {label}: ingen forbindelse ved sondradius {rp:.2f}")
            return None
        mm = lab == comp[0]
        idx = -np.ones(shape, dtype=np.int64)
        nodes = np.argwhere(mm)
        idx[mm] = np.arange(len(nodes))
        rows, cols, w = [], [], []
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    if (dx, dy, dz) <= (0, 0, 0):
                        continue
                    sh = nodes + np.array([dx, dy, dz])
                    okk = np.all((sh >= 0) & (sh < shape), axis=1)
                    a_ = np.arange(len(nodes))[okk]
                    b_ = idx[sh[okk, 0], sh[okk, 1], sh[okk, 2]]
                    keep = b_ >= 0
                    a_, b_ = a_[keep], b_[keep]
                    cmid = 0.5 * (clr3[tuple(nodes[a_].T)] + clr3[tuple(nodes[b_].T)])
                    step = h * math.sqrt(dx * dx + dy * dy + dz * dz)
                    rows.append(a_)
                    cols.append(b_)
                    w.append(step * (1 + 3 * np.exp(-cmid)))
        rows, cols, w = np.concatenate(rows), np.concatenate(cols), np.concatenate(w)
        gr = coo_matrix((w, (rows, cols)), shape=(len(nodes), len(nodes))).tocsr()
        src = idx[startmask & mm]
        src = src[src >= 0]
        dist, pred, srcs = dijkstra(gr, directed=False, indices=src, min_only=True, return_predecessors=True)
        tg = idx[targetmask & mm]
        tg = tg[tg >= 0]
        t = tg[np.argmin(dist[tg])]
        seq = [t]
        while pred[seq[-1]] >= 0:
            seq.append(pred[seq[-1]])
        pts = np.array([G.reshape(*shape, 3)[tuple(nodes[i])] for i in seq])[::-1]
        cl = np.array([clr3[tuple(nodes[i])] for i in seq])[::-1]
        length = float(np.sum(np.linalg.norm(np.diff(pts, axis=0), axis=1)))
        # kantrester
        cnt = collections.Counter()
        mind = {}
        imn = int(np.argmin(cl))
        print(f"        smaleste punkt paa sti: {coords(pts[imn])} klaring {cl[imn]:.2f}")
        for p, c in zip(pts[::2], cl[::2]):
            if np.linalg.norm(p - c0) > 68:
                continue
            for j in tree.query_ball_point(p, c + 1.7 + 0.9):
                if np.linalg.norm(p - xyz[j]) - rad[j] <= c + 0.9:
                    ci, rn, num, an = meta[j]
                    key = (('egen' if ci == ix else 'nabo'), rn, num - off)
                    cnt[key] += 1
        a106 = [xyz[j] for j, m_ in enumerate(meta) if m_[0] == ix and m_[2] == 106 + off and m_[3] in ('CG', 'OD1', 'ND2', 'CB')]
        d106 = min(np.min(np.linalg.norm(pts - q, axis=1)) for q in a106)
        g60 = [xyz[j] for j, m_ in enumerate(meta) if m_[0] == ix and m_[2] == 60 + off and m_[3] in ('CD', 'OE1', 'OE2', 'CA')]
        d60 = min(np.min(np.linalg.norm(pts - q, axis=1)) for q in g60) if g60 else float('nan')
        print(f"   STI {label}: sondradius {rp:.2f}; lengde {length:.1f} A; min klaring langs sti {cl.min():.2f}; punkter {len(pts)}; min avstand sti-Asn106(side-kjede/CB) {d106:.2f} A; sti-rest60(CD/OE/CA) {d60:.2f} A")
        print(f"        start {coords(pts[0])} -> slutt {coords(pts[-1])}")
        top = cnt.most_common(22)
        print("        kantrester (antall sti-punkter): " + ', '.join(f"{k[0][0]}:{k[1]}{k[2]}x{v}" for k, v in top))
        return pts
    ext = rc3 >= 71.0
    sphere = lambda p, r_: (np.linalg.norm(G - p, axis=1) < r_).reshape(shape)
    p_nd2, p_od1 = res_atom(ix, 106 + off, 'ND2'), res_atom(ix, 106 + off, 'OD1')
    if p_nd2 is None:
        p_nd2, p_od1 = res_atom(ix, 106 + off, 'CG1'), res_atom(ix, 106 + off, 'CG2')
    mid = (p_nd2 + p_od1) / 2
    p60 = res_atom(ix, 60 + off, 'CD')
    if p60 is None:
        p60 = res_atom(ix, 60 + off, 'CA')
    starts = [('Fe-sete', sphere(fe, 3.5)), ('Asn106-sidekjede (<3.0 fra ND2/OD1-midtpunkt)', sphere(mid, 3.0)), ('rest60 (CD/CA, <3.0)', sphere(p60, 3.0))]
    for label, sm in starts:
        bx = bottleneck(sm, ext)
        bc = bottleneck(sm, cav)
        print(f"   FLASKEHALS {label} -> ytre losning (r>=71): sondradius {bx}; -> hulrom: {bc}")
        if bx is not None and bx >= 0.2:
            path_between(sm, ext, max(bx - 0.05, 0.0), f'{label} -> UTSIDE')
        if bx is None:
            print("      (ingen forbindelse til utsiden selv ved sondradius 0: blokkert av proteinatomer i den statiske modellen)")


if __name__ == "__main__":
    main()
