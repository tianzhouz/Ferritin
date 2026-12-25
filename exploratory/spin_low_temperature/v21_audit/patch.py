from pathlib import Path
src=Path("atg_engine_v2.py").read_text(encoding="utf-8-sig")
src=src.replace("L = [None] * (n + 1)","L = R  # rolling cut cache: each consumed environment is replaced in place")
src=src.replace("for i in range(n - 1, -1, -1):\n        R[i]","for i in range(n - 1, 0, -1):\n        R[i]")
src=src.replace("    for sw in range(sweeps):","    last_two_site_loss = None\n    local_trace = []\n    for sw in range(sweeps):")
src=src.replace("        trace.append((sw + 1", """        local_trace.append(float(energy))
        if use_two_site:
            last_two_site_loss = float(max_trunc)
        # Sites 1..n-1 are right orthonormal, and R[1] was refreshed.
        energy = _update_right(R[1], A[0], mpo[0]).item() / np.vdot(A[0], A[0]).real
        trace.append((sw + 1""")
src=src.replace('"max_trunc_err": float(max_trunc),','"max_trunc_err": last_two_site_loss, "local_trace": local_trace,')
src=src.replace('A_work = [t.copy() for t in A]', 'A_work = list(A)  # entries replaced only')
src=src.replace('u, s, vt = np.linalg.svd(T.reshape(cl_i * di, cr_i), full_matrices=False)','u, transfer = np.linalg.qr(T.reshape(cl_i * di, cr_i), mode="reduced")').replace('u.reshape(cl_i, di, len(s))','u.reshape(cl_i, di, u.shape[1])').replace('np.diag(s) @ vt, A_work','transfer, A_work')
Path('v21_audit/engine_v21.py').write_text(src,encoding='utf8')
