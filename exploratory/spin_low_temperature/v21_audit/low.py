import sys
sys.path.append('..')
from run_ferritin_validation import build_ferrihydrite_cluster,exact_csr
from u1 import *
import csv
J,D,*_=build_ferrihydrite_cluster(4,10)
H=exact_csr(4,6,J,D=D).real.toarray()
labels=10-np.indices((6,)*4).reshape(4,-1).sum(0)
E=[];M=[];errs=[]
for m in range(-10,11):
 ix=np.where(labels==m)[0]
 e=np.linalg.eigvalsh(H[np.ix_(ix,ix)])
 E.extend(e);M.extend([m]*len(e))
 if m>=0:
    v=solve(J,D,tuple(range(4)),m,36,5)[0]
    errs.append(abs(v-e[0]))
print('max error',max(errs),errs)
E=np.array(E);M=np.array(M)
np.savez('four_levels.npz',J=J,D=D,E=E,M=M,errors=errs)
with open('lowT.csv','w',newline='') as f:
 w=csv.writer(f);w.writerow(['B','T','M_exact','M_pair','abs_error','excluded_prob'])
 for B in (.5,5):
    h=2*.671714*B
    a=E-h*M
    i=a.argmin()
    print(B,M[i],np.sort(a)[:5])
    for T in (.1,.5,1,2,3,5,10,20):
        p=np.exp(-(a-a.min())/T);p/=p.sum()
        exact=p@M
        m=M[i]
        pair=m*np.tanh(h*m/T)
        vals=[B,T,exact,pair,abs(pair-exact),1-p[i]*(1+np.exp(-2*h*m/T))]
        print(*np.round(vals,6));w.writerow(vals)
