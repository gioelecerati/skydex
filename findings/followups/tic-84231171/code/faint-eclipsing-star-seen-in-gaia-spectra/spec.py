"""TIC 84231171: does the faint eclipsing star (Ab) show in Gaia's raw spectra, and how fast does it move? Each star has its own unknown spectrum. Free: K1 (bright star), slow 55.4-day motion (cos, sin), K2 (faint star). Visits during eclipses are left out."""
import numpy as np,multiprocessing as mp,pandas as pd
from scipy.optimize import minimize
from sp import spectra
LO,HI=12,250
T0,P,PO=2829.770778,2.12747631,55.415
r,X,W,dv=spectra('a');t=r.t.to_numpy();ph0=((t-T0)/P)%1;g=(abs((ph0+.25)%.5-.25)>.045);r,X,W,t,ph0=r[g],X[g],W[g],t[g],ph0[g]
n=X.shape[1];F=np.fft.rfft(X,axis=1);kk=np.arange(F.shape[1]);h=(kk>=LO)&(kk<=HI);F=F[:,h];kk=kk[h]
s_=np.sin(2*np.pi*ph0);c_,d_=np.cos(2*np.pi*t/PO),np.sin(2*np.pi*t/PO)
ph=lambda v:np.exp(-2j*np.pi*np.outer(v/dv,kk)/n)
def solve(vA,vB,F,w,reg=.005):
    w=w[:,None];A,B=ph(vA),ph(vB);R=reg*w.sum();a=(w*abs(A)**2).sum(0)+R;d=(w*abs(B)**2).sum(0)+R;b=(w*np.conj(A)*B).sum(0);p=(w*np.conj(A)*F).sum(0);z=(w*np.conj(B)*F).sum(0);D=a*d-abs(b)**2;x=(d*p-b*z)/D;y=(a*z-np.conj(b)*p)/D;return (w*abs(F-x*A-y*B)**2).sum(),x,y
def one(vA,F,w,reg=.005):w=w[:,None];A=ph(vA);x=(w*np.conj(A)*F).sum(0)/((w*abs(A)**2).sum(0)+reg*w.sum());return (w*abs(F-x*A)**2).sum(),x
def vel(q,s_=s_,c_=c_,d_=d_):o=q[1]*c_+q[2]*d_;return -q[0]*s_+o,q[3]*s_+o
def fit1(F=F,w=W,sc=1.):return minimize(lambda q:one(vel([*q,0])[0],F,w)[0]/sc,(75.4,-7.6,10.3),method='Nelder-Mead',options=dict(xatol=.005,fatol=.02,initial_simplex=[(75,-7.6,10.3),(78,-7.6,10.3),(75,-5,10.3),(75,-7.6,13)]))
def fit(F=F,w=W,sc=1.,x0=(75.4,-7.6,10.3,150.),reg=.005):
    S=np.array([[0,0,0,0],[2,0,0,0],[0,2,0,0],[0,0,2,0],[0,0,0,10.]])+np.array(x0);return minimize(lambda q:solve(*vel(q),F,w,reg)[0]/sc,x0,method='Nelder-Mead',options=dict(xatol=.01,fatol=.03,initial_simplex=S,maxiter=800))
KS=np.arange(-250,251,10.)
def scan(F,w,sc,q):return np.array([solve(*vel([*q[:3],k]),F,w)[0]/sc for k in KS])
if __name__=='__main__':
    print('visits outside eclipses',len(t),'of',len(g));a=fit1();SC=a.fun/F.size;a=fit1(sc=SC);print('bright star alone: K1 %.2f slow motion %.2f %.2f'%tuple(a.x),'size %.2f'%np.hypot(*a.x[1:]))
    z=scan(F,W,SC,a.x);z=z.max()-z;print('gain with a second star, by its swing K2 (own unknown spectrum):');print(' '.join('%d:%.0f'%(k,v) for k,v in zip(KS,z)))
    b=min((fit(sc=SC,x0=(*a.x,k)) for k in(120.,150.,180.)),key=lambda s:s.fun);print('both stars: K1 %.2f slow %.2f %.2f K2 %.2f'%tuple(b.x),'misfit %.1f against one star %.1f'%(b.fun,a.fun))
    for reg in(.001,.02,.05):print('  smoothing',reg,min((fit(sc=SC,x0=(*a.x,k),reg=reg) for k in(130.,150.,170.)),key=lambda s:s.fun).x.round(2))
