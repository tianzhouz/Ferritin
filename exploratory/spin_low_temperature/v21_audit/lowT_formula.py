"""Four-site model only. B in tesla, T in kelvin, return moment in mu_B per cluster."""
import numpy as np
def moment(B,T):
    if T<=0: raise ValueError("T must be positive")
    m=np.arange(-5,6)
    x=.1076697129692434*m*m+1.343428*B*m
    w=np.exp((x-x.max())/T)
    return 2*(m@w)/w.sum()
if __name__=='__main__':
    print(moment(.5,1))
