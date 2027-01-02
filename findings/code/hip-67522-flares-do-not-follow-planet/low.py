import numpy as np
from blind import *
def go(get,lab):
    for thr,n in((3,3),(2.5,4),(2,6)):
        I=O=0;out=[]
        for s in get[1]:
            t,f=get[0](s);r,sd=detrend(t,f/model(t));
            for a in find(t,r,sd,thr,n):
                p=((a[0]-T0)/P)%1
                if min(abs(a[0]-2461119.274),1)<.02:continue
                out.append('%.3f'%p);I+=p<.2;O+=p>=.2
        print(lab,thr,n,'in',I,'out',O,out)
L=lambda s:load(s)[:2]
go((L,(11,38,64)),'old 120s');go((L,(101,102)),'new 120s')
def F(s):
    d=fits.open(f'fs{s:04d}.fits')[1].data;q=(d['QUALITY']==0)&np.isfinite(d['PDCSAP_FLUX'])&np.isfinite(d['TIME']);d=d[q];t=d['TIME'].astype(float)+2457000;f=d['PDCSAP_FLUX'].astype(float)
    # 20 s data: clip single-cadence spikes, bin to 120 s
    b=np.floor(t*720).astype(np.int64);u,i=np.unique(b,return_inverse=True);o=np.array([0.]*len(u));tt=np.zeros(len(u));ix=np.argsort(i,kind='stable');sp=np.r_[0,np.cumsum(np.bincount(i))]
    for k in range(len(u)):
        j=ix[sp[k]:sp[k+1]];v=np.sort(f[j]);v=v[1:-1] if len(v)>=5 else v;o[k]=v.mean();tt[k]=t[j].mean()
    return tt,o/np.median(o)
go((F,(101,102)),'new 20s ')
