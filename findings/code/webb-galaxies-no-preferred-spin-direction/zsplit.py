import numpy as np,glob
from astropy.io import fits
M={'gds':'gds-g','gdn':'gdn-g','ceers':'ceers-full','cosE':'cosmos-east','cosW':'cosmos-west','udsN':'uds-north','udsS':'uds-south'};Q=np.load('scores.npz');S={'broad':[],'clean':[]}
from scipy.spatial import cKDTree
for n,k in M.items():
    f=[x for x in glob.glob('pz/**/*zout*',recursive=True) if k in x]
    if not f:print('no z',n);continue
    d=fits.open(f[0])[1].data;rec=np.load(f'st_{n}.npz')['rec'];o=np.load(f'ft_{n}.npy');c=np.cos(np.radians(rec[0,1]));t=cKDTree(np.c_[d['ra']*c,d['dec']]);D,j=t.query(np.c_[rec[:,0]*c,rec[:,1]]);ok=D*3600<.5;z=np.where(ok,d['z_phot'][j],-1)
    con=(np.sign(o[:,3])==np.sign(o[:,0]))&(np.sign(o[:,5])==np.sign(o[:,0]));b=abs(o[:,0])>.2;so=n in('gds','udsN','udsS')
    for t_,m in(('broad',b),('clean',b&con&(Q[n]>.12))):S[t_]+=[(z[i],o[i,0]<0,so) for i in np.where(m&(z>0))[0]]
for t_,v in S.items():
    v=np.array(v,float)
    for a,b in((0,.5),(.5,1),(1,1.5),(1.5,2.5),(2.5,12)):
        m=(v[:,0]>=a)&(v[:,0]<b);N=m.sum();h=np.where(v[m,2]==1,v[m,1],1-v[m,1]);print(t_,a,b,'CW',int(v[m,1].sum()),'CCW',int(N-v[m,1].sum()),'%.3f +- %.3f'%(v[m,1].mean(),.5/N**.5),'hemisphere-signed %.3f'%(h.mean()-.5))
