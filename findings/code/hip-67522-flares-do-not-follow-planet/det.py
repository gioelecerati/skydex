import numpy as np
from astropy.io import fits
from scipy.ndimage import binary_dilation
P,T0=6.9594731,2458604.02376
OLD=[2458608.290,2458609.676,2459334.890,2459334.981,2459335.173,2459342.014,2460042.757,2460044.282,2460045.424,2460052.991,2460059.608,2460065.829]
def load(s):
    d=fits.open(f's{s:04d}.fits')[1].data;q=(d['QUALITY']==0)&np.isfinite(d['PDCSAP_FLUX'])&np.isfinite(d['TIME']);d=d[q];t=d['TIME'].astype(float)+2457000
    return t,d['PDCSAP_FLUX'].astype(float)/np.nanmedian(d['PDCSAP_FLUX']),d['SAP_BKG'].astype(float),d['POS_CORR1'].astype(float),d['POS_CORR2'].astype(float)
def detrend(t,f,w=.35):
    # local quadratic fits, iteratively masking positive outliers
    bad=np.zeros(len(t),bool);r=np.zeros(len(t));seg=np.cumsum(np.r_[0,np.diff(t)>.1])
    for it in range(5):
        m=np.full(len(t),np.nan)
        for g in np.unique(seg):
            i=np.where(seg==g)[0]
            if len(i)<30:continue
            tt=t[i];c=np.arange(tt[0],tt[-1]+.04,.04);v=[]
            for x in c:
                k=i[(abs(tt-x)<w/2)&~bad[i]]
                if len(k)<25:v.append(np.nan);continue
                u=(t[k]-x)/w;v.append(np.polyfit(u,f[k],2,w=(1-(2*u)**2).clip(.01))[-1])
            v=np.array(v);o=np.isfinite(v);m[i]=np.interp(tt,c[o],v[o]) if o.sum()>1 else np.nan
        r=f-m;s=1.4826*np.nanmedian(abs(r-np.nanmedian(r)));hi=r>2.5*s
        # mask runs of >=3 high points, widened
        n=np.zeros(len(t),bool);j=0
        while j<len(t):
            if hi[j]:
                e=j
                while e<len(t) and hi[e]:e+=1
                if e-j>=3:n[max(0,j-3):e+2*(e-j)+5]=True
                j=e
            else:j+=1
        bad=n
    return r,s
def find(t,r,s,thr=3,n=3):
    hi=r>thr*s;o=[];j=0
    while j<len(t):
        if hi[j]:
            e=j
            while e<len(t) and hi[e]:e+=1
            if e-j>=n:
                k=j+np.argmax(r[j:e])
                if o and t[j]-o[-1][3]<.02:
                    if r[k]>o[-1][1]:o[-1][0],o[-1][1]=t[k],r[k]
                    o[-1][2]+=e-j;o[-1][3]=t[e-1]
                else:o.append([t[k],r[k],e-j,t[e-1]])
            j=e
        else:j+=1
    return o
if __name__=='__main__':
    for s in(11,38,64):
        t,f,b,x,y=load(s);r,sd=detrend(t,f);print(s,'rms %.0f ppm'%(sd*1e6),'days',len(t)/720)
        for a in find(t,r,sd):
            d=min(OLD,key=lambda z:abs(z-a[0]));print('  %.3f amp %.4f n %d ph %.3f %s'%(a[0],a[1],a[2],((a[0]-T0)/P)%1,'PUBLISHED' if abs(d-a[0])<.03 else ''))
