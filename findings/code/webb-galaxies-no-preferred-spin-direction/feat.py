import numpy as np,sys,os
from chir import chir
from concurrent.futures import ProcessPoolExecutor as E
def one(a):
    s,r=a; x=chir(s[:2],s[2],r); u=chir(s[:1],s[2],r); v=chir(s[1:2],s[2],r)
    return (*x,u[0],u[2],v[0],v[2],(s[2]>0)[24:105,24:105].mean(),r[4]/r[9]/r[10],r[8],r[6]/r[5])
if __name__=='__main__':
    for n in sys.argv[1:]:
        z=np.load(f'st_{n}.npz');rec,st=z['rec'],z['st']
        with E(4) as ex: o=np.array(list(ex.map(one,zip(st,rec),chunksize=50)))
        np.save(f'ft_{n}.npy',o);print(n,o.shape,flush=True)
