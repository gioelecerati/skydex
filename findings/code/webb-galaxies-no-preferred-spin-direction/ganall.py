import numpy as np,sys
from gan import one
from concurrent.futures import ProcessPoolExecutor as E
for n in sys.argv[1:]:
    z=np.load(f'st_{n}.npz');rec,st=z['rec'],z['st'];g=(rec[:,6]/rec[:,5]>.5)&(rec[:,8]>6);ix=np.where(g)[0]
    with E(4) as ex:
        a=np.array(list(ex.map(one,((st[i],rec[i]) for i in ix),chunksize=40)))[:,0];m=np.array(list(ex.map(one,((st[i][:,:,::-1],rec[i]) for i in ix),chunksize=40)))[:,0]
    f=np.zeros((len(rec),2));f[ix]=np.c_[a,m];np.save(f'gan2_{n}.npy',f);print(n,flush=True)
