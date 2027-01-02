# the published recipe: 35 radii x 360 angles, 5x5 median, peaks per radius, slope of a line through the peaks; >=30 peaks, |slope|>=0.35
import numpy as np,sys
from scipy.ndimage import median_filter,map_coordinates,gaussian_filter1d
from scipy.signal import find_peaks
from concurrent.futures import ProcessPoolExecutor as E
TH=np.radians(np.arange(360))
def one(a):
    s,r=a;im=np.nan_to_num(s[:2].astype('f8')).sum(0);im=np.where(s[2]>0,0,im);im=median_filter(im,5)
    R=min(3*r[8],62);rad=np.linspace(.3*r[8],R,35);P=map_coordinates(im,[64+rad[:,None]*-np.cos(TH)*-1,64+rad[:,None]*np.sin(TH)],order=1)
    pr=[]
    for i,l in enumerate(P):
        l=gaussian_filter1d(l,4,mode='wrap');sd=max(l.std(),1e-6)
        for j in find_peaks(np.r_[l,l[:40]],prominence=max(.5*sd,.03*abs(l.mean())))[0]:
            if j<360: pr.append((i,j))
    if len(pr)<30: return 0,len(pr)
    pr=np.array(pr,float)
    # follow arms: link peaks to chains (angle step <25 deg per radius), slope = peak-weighted mean slope
    ch=[];
    for i in range(35):
        for j in pr[pr[:,0]==i,1]:
            b=None
            for c in ch:
                dj=(j-c[-1][1]+180)%360-180
                if 0<i-c[-1][0]<=2 and abs(dj)<25 and (b is None or abs(dj)<b[0]): b=(abs(dj),c,dj)
            if b: b[1].append((i,b[1][-1][1]+b[2]))
            else: ch.append([(i,j)])
    ch=[np.array(c) for c in ch if len(c)>=6]
    if sum(map(len,ch))<30: return 0,sum(map(len,ch))
    w=np.array([len(c) for c in ch],float);sl=np.array([np.polyfit(c[:,0],c[:,1],1)[0] for c in ch]);return (w*sl).sum()/w.sum(),w.sum()
if __name__=='__main__':
    for n in sys.argv[1:]:
        z=np.load(f'st_{n}.npz');rec,st=z['rec'],z['st'];g=(rec[:,6]/rec[:,5]>.5)&(rec[:,8]>6);ix=np.where(g)[0]
        with E(4) as ex:o=np.array(list(ex.map(one,((st[i],rec[i]) for i in ix),chunksize=40)))
        f=np.zeros((len(rec),2));f[ix]=o;np.save(f'gan_{n}.npy',f);k=abs(f[:,0])>=.35
        if n=='gds':
            L=np.loadtxt('shamir.txt');L=L[L[:,0]<=263];d=np.hypot((L[:,None,1]-rec[None,:,0])*.8846,L[:,None,2]-rec[None,:,1])*3600;y=(d.min(0)<.6);lab=np.where(L[d.argmin(0),0]<=105,1,-1)
            for c in(.35,1,2,3):q=y&(abs(f[:,0])>c);a=(np.sign(f[q,0])==lab[q]).mean();print('cut',c,'listed',q.sum(),'same-sign',round(a,3),'all',(abs(f[:,0])>c).sum())
        print(n,[(c,(f[:,0]>c).sum(),(f[:,0]<-c).sum()) for c in(.35,1,2)],flush=True)
