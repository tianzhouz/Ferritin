import engine_v21 as m,numpy as np
J=np.array([[0.,1.],[1.,0.]])
W,o=m.build_real_svd_mpo(J,d=2)
r=m.dmrg_ground_state(W,o,chi_max=1,sweeps=3,two_site_sweeps=3)
print(r['local_trace'],r['energy'])
np.savez('dimer.npz',J=J,trace=r['trace'],local=r['local_trace'],A=r['mps'][0],B=r['mps'][1])
