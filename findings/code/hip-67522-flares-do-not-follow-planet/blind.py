import numpy as np,batman
from det import *
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
def tr(t,T,P_,rp,a,inc):
    q=batman.TransitParams();q.t0=T;q.per=P_;q.rp=rp;q.a=a;q.inc=inc;q.ecc=0;q.w=90;q.u=[.22,.27];q.limb_dark='quadratic';return batman.TransitModel(q,t,supersample_factor=3,exp_time=120/86400).light_curve(q)
def model(t):return tr(t,T0,P,.0668,11.7,89.2)*tr(t,2458602.50256,14.334892,.054,21.8,89.5)
if __name__=='__main__':
    ev=[]
    for s in(11,38,64,101,102):
        t,f,b,x,y=load(s);r,sd=detrend(t,f/model(t));c=find(t,r,sd);n=0
        for a in c:ev.append((s,t,r,sd,b,x,y,a))
        g=np.diff(t)[np.diff(t)<.01].sum();print(s,'rms %.0f ppm live %.1f d, candidates %d'%(sd*1e6,len(t)/720,len(c)))
        if s<100:
            for a in c:
                d=min(OLD,key=lambda z:abs(z-a[0]));print('  %.3f amp %.4f n %d ph %.3f %s'%(a[0],a[1],a[2],((a[0]-T0)/P)%1,'PUBLISHED' if abs(d-a[0])<.03 else ''))
    k=np.random.default_rng(67522).permutation(len(ev));np.save('key.npy',np.array([(ev[i][0],ev[i][7][0],ev[i][7][1],ev[i][7][2]) for i in k]))
    N=len(ev);C=6;R=-(-N//C);fig,ax=plt.subplots(R*2,C,figsize=(21,R*3.4),gridspec_kw=dict(height_ratios=[3,1]*R))
    for a in ax.flat:a.axis('off')
    for j,i in enumerate(k):
        s,t,r,sd,b,x,y,e=ev[i];m=abs(t-e[0])<.13;A=ax[j//C*2,j%C];B=ax[j//C*2+1,j%C]
        for q in(A,B):q.axis('on');q.set_xticks([])
        A.plot((t[m]-e[0])*24,r[m]*1e3,'k.-',ms=3,lw=.5);A.axhline(3*sd*1e3,c='r',lw=.5);A.axhline(0,c='b',lw=.5);A.set_title(str(j),fontsize=9);B.plot((t[m]-e[0])*24,b[m]/np.median(b[m])-1,'g',lw=.8);B.plot((t[m]-e[0])*24,(x[m]-np.median(x[m]))*2,'m',lw=.6);B.set_ylim(-.15,.15)
    plt.tight_layout(pad=.3);plt.savefig('blind.png',dpi=60);print(N)
