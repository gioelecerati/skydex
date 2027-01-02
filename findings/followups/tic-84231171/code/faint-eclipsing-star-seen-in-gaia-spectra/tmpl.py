"""Template: mean Gaia spectrum of one quiet star at speed zero, smeared for the rotation of star Ab (locked to the orbit)."""
import numpy as np,functools
from sp import spectra
L={4534:1603267143629157120,4834:1859954627138933888,5042:1927832221552344576,5243:231618931920424704,5292:2005238836596868224,5360:1807953155988203264,5564:2928593411513650944,5816:3210312170555686272}
@functools.cache
def raw(T):
    r,X,W,dv=spectra(str(L[T]));k=np.isfinite(r.v);r,X,W=r[k],X[k],W[k];F=np.fft.rfft(X,axis=1);n=X.shape[1];q=np.arange(F.shape[1]);return (W[:,None]*F*np.exp(2j*np.pi*np.outer(r.v/dv,q)/n)).sum(0)/W.sum(),dv,n,len(r)
def tmpl(T,vrot=21.,kk=None):
    F,dv,n,_=raw(T);q=np.arange(len(F));x=np.linspace(-1,1,401);g=.4*np.sqrt(1-x*x)*2/np.pi/(1-.6/3)+.6*(1-x*x)/2/(1-.6/3);g/=g.sum();R=(g[:,None]*np.exp(-2j*np.pi*np.outer(x*vrot/dv,q)/n)).sum(0);return (F*R)[kk]
