import numpy as np,sys
from scipy.ndimage import map_coordinates,gaussian_filter
S=64;NT=128;NR=24
th=np.arange(NT)*2*np.pi/NT
def chir(im,mk,rec):
    """im: (2,129,129) noise-normalised. returns S (signed), strength, per m."""
    im=np.nan_to_num(im.astype('f8'),posinf=0,neginf=0).sum(0); mk=mk>0
    X,Y,a,b,t,r50=rec[2],rec[3],rec[5],rec[6],rec[7],rec[8]
    yy,xx=np.mgrid[-S:S+1,-S:S+1]; R=np.hypot(xx,yy); bg=np.median(im[(R>50)&~mk]) if ((R>50)&~mk).sum()>200 else 0
    im=im-bg; w=(~mk).astype(float)
    # centre: brightest smoothed pixel near centroid
    g=gaussian_filter(np.where(mk,0,im),1.5); c=slice(S-8,S+9); j,i=np.unravel_index(np.argmax(g[c,c]),(17,17)); 
    jj,ii=j+S-8,i+S-8; q=g[jj-1:jj+2,ii-1:ii+2]; q=q-q.min(); cy=jj+(q.sum(1)@[-1,0,1])/q.sum(); cx=ii+(q.sum(0)@[-1,0,1])/q.sum()
    f=np.clip(b/a,.35,1); rmin,rmax=.5*r50,min(2.6*r50,S-4)
    u=np.linspace(np.log(max(rmin,2.)),np.log(rmax),NR); r=np.exp(u)
    # deproject: r in disc plane, minor axis squeezed by f ; area-preserving scaling so that r ~ sqrt(ab)
    rr=r[:,None]/np.sqrt(f); px=rr*np.cos(th); py=rr*np.sin(th)*f
    x=cx+px*np.cos(t)-py*np.sin(t); y=cy+px*np.sin(t)+py*np.cos(t)
    P=map_coordinates(gaussian_filter(im,.8),[y,x],order=1,mode='constant'); W=map_coordinates(w,[y,x],order=1,mode='constant')>.9
    Pm=np.where(W,P,np.nan); 
    if W.mean()<.7: return 0,0,0
    med=np.nanmedian(Pm,1); med=np.where(np.isfinite(med),med,0); D=np.where(W,P-med[:,None],0)
    s=np.nanstd(np.where(W,D,np.nan),1); D=D/np.maximum(med,np.median(med)*.1)[:,None] if np.median(med)>0 else D*0
    D=np.clip(D,-1,1)*np.hanning(NR+2)[1:-1][:,None]
    F=np.fft.fft(D,axis=1)[:,1:6]; G=np.fft.fft(F,n=128,axis=0)     # radial log freq
    k=np.fft.fftfreq(128,d=u[1]-u[0])*2*np.pi; A=np.abs(G)**2
    m=np.arange(1,6); pos=np.zeros(5);neg=np.zeros(5)
    for z in range(1,5):          # m=2..5 and m=1
        pass
    for z in range(5):
        p=k/m[z]                  # cot pitch ; 0.8<|p|<5 -> pitch 11-50 deg
        pos[z]=A[(p>.8)&(p<5),z].max(initial=0); neg[z]=A[(p<-.8)&(p>-5),z].max(initial=0)
    wt=np.array([.5,1,1,1,0.5]); a1,a2=(pos*wt).sum(),(neg*wt).sum()
    return (a1-a2)/(a1+a2+1e-9),np.sqrt(max(a1,a2))/np.sqrt((np.abs(D)**2).sum()+1e-9)/1.,np.sqrt(max(a1,a2))
def cat(n):
    z=np.load(f'st_{n}.npz'); return z['rec'],z['st']
if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor as E
    for n in sys.argv[1:]:
        rec,st=cat(n)
        o=np.array([chir(s[:2],s[2],r) for s,r in zip(st,rec)]); 
        # exact mirror check
        mir=[]
        for s,r in list(zip(st,rec))[:150]:
            q=r.copy(); q[7]=-(r[7]) ; 
            mir.append(chir(s[:2,:,::-1],s[2,:,::-1],q)[0])
        print(n,len(o),'mirror antisym max err',np.abs(np.array(mir)+o[:150,0]).max(),np.median(np.abs(np.array(mir)+o[:150,0]))); np.save(f'ch_{n}.npy',o)
