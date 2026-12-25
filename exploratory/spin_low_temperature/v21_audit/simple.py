import numpy as np,csv
z=np.load('four_levels.npz');E,M=z['E'],z['M']
m=np.arange(-5,6)
a=np.array([E[M==i].min() for i in m])
K=(a[5]-a[0])/25
print(K,a-a[0],max(abs(a-a[5]+K*m*m)))
with open('simple.csv','w',newline='') as f:
 w=csv.writer(f);w.writerow(['B','T','exact','quadratic','11states','two_lowest'])
 for B in [.5,5]:
    h=1.343428*B
    for T in [.1,.5,1,2,3,5,10,20]:
        def avg(e,x):
            u=e-h*x;p=np.exp(-(u-u.min())/T);return p@x/p.sum()
        i=(E-h*M).argsort()[:2]
        row=[B,T,avg(E,M),avg(-K*m*m,m),avg(a,m),avg(E[i],M[i])]
        w.writerow(row);print(*np.round(row,6))
