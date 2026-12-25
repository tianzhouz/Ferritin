from pathlib import Path
s=Path('engine_v22.py').read_text(encoding='utf8')
s=s.replace('    init_state: list[int] | None = None,','    init_state: list[int] | None = None,\n    warm_mps=None,  # tensors must follow this MPO order')
s=s.replace('    # Right-canonicalize from right to left','''    if warm_mps is not None:
        if len(warm_mps)!=n or init_state is not None: raise ValueError("invalid restart")
        A=[]
        bond=1
        for i,x in enumerate(warm_mps):
            if np.iscomplexobj(x) or x.ndim!=3 or x.shape[:2]!=(bond,dims[i]) or x.shape[2]>chi_max:
                raise ValueError("incompatible restart tensor")
            A.append(np.array(x,dtype=float,copy=True))
            bond=x.shape[2]
        if bond!=1: raise ValueError("invalid boundary")
    # Right-canonicalize from right to left''')
s=s.replace('    orientation = []','''    orientation = []
    if warm_mps is not None:
        best_energy=float(_update_right(R[1],A[0],mpo[0]).item()/np.vdot(A[0],A[0]).real)
        best_state=[x.copy() for x in A]
        best_sweep,best_flip=0,False''')
s=s.replace('        trace.append((sw + 1','''        if take_flip:
            A=[x.copy() for x in flipped]
            for k in range(n-1,0,-1):
                R[k]=_update_right(R[k+1],A[k],mpo[k])
            energy=reverse_energy
        trace.append((sw + 1''').replace('if sw >= 1 and abs(prev_e - energy) < tol:', 'if not take_flip and sw >= max(1,two_site_sweeps-1) and abs(prev_e - energy) < tol:')
Path('engine_v23.py').write_text(s,encoding='utf8')
s=Path('run22.py').read_text(encoding='utf-8-sig').replace('engine_v22','engine_v23').replace("Path('corrected22')","Path('refined23')").replace("for row in csv.DictReader", "for chi in (18,24):\n  for row in csv.DictReader").replace('    t=time.perf_counter()',"""    key=name+str(seed)
    prev=np.load(Path('corrected22')/(key+'.npz') if chi==18 else out/(key+'_18.npz'))
    row['E']=float(prev['E'])
    t=time.perf_counter()""").replace('chi_max=18,sweeps=6,two_site_sweeps=2,tol=1e-6','warm_mps=[prev[f"A{i}"] for i in range(12)],chi_max=chi,sweeps=8,two_site_sweeps=int(chi>18),tol=1e-9').replace('{name}{seed}.npz','{name}{seed}_{chi}.npz').replace('name seed oldE','name seed chi oldE').replace('v=[name,seed,row','v=[name,seed,chi,row')
Path('run23.py').write_text(s,encoding='utf8')
