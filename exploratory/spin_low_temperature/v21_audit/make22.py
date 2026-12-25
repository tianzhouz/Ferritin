from pathlib import Path
s=Path("engine_v21.py").read_text(encoding='utf8')
s=s.replace('    for sw in range(sweeps):','''    if sweeps<1: raise ValueError("sweeps must be positive")
    # Compare the two actual states under the original MPO. No sign assumption.
    best_energy = np.inf
    orientation = []
    for sw in range(sweeps):''')
s=s.replace('        trace.append((sw + 1','''        flipped = [x[:, ::-1, :] for x in A]
        env = np.ones((1,1,1))
        for k in range(n-1,-1,-1):
            env = _update_right(env, flipped[k], mpo[k])
        reverse_energy = float(env.item()/np.vdot(A[0],A[0]).real)
        take_flip = reverse_energy < energy - 1e-12*max(1,abs(energy))
        candidate = reverse_energy if take_flip else energy
        orientation.append((sw+1, float(energy), reverse_energy, bool(take_flip)))
        if candidate < best_energy:
            best_energy = float(candidate)
            best_state = [x.copy() for x in (flipped if take_flip else A)]
            best_sweep = sw+1
            best_flip = bool(take_flip)
        trace.append((sw + 1''')
s=s.replace('    # Compute local magnetic expectations','''    # Keep raw sweep trace for diagnosis; measure only the retained state.
    A, energy = best_state, best_energy
    # Compute local magnetic expectations''')
s=s.replace('"energy": float(energy),','"energy": float(energy), "orientation_trace": orientation, "best_sweep": best_sweep, "flipped": best_flip,')
Path('engine_v22.py').write_text(s,encoding='utf8')
