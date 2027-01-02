"""Search for the lines of the faint eclipsing star Ab with real spectra of quiet stars as template. The bright star keeps an own unknown spectrum. Free: strength s, swing K2, and a shift of the template."""
import numpy as np
from spec import *
from tmpl import tmpl,L
a=fit1();SC=one(vel([*a.x,0])[0],F,W)[0]/F.size;q0=a.x
def gain(Tm,q,K2,off,F=F,W=W,reg=.005,sg=1,rel=None):
    vA,vB=vel([*q,K2]) if rel is None else rel;w=W[:,None];A=ph(vA);B=Tm*ph(vB+off);d=(w*abs(A)**2).sum(0)+reg*w.sum();pr=lambda Y:Y-A*((w*np.conj(A)*Y).sum(0)/d);f,b=pr(F),pr(B);N=(w*np.real(np.conj(b)*f)).sum();D=(w*abs(b)**2).sum();return N/D,N*abs(N)/D/SC,(SC/2/D)**.5*1.
if __name__=='__main__':
    K=np.arange(-250,251,5.);O=np.arange(-60,61,5.)
    for T in L:
        m=tmpl(T,kk=kk);Z=np.array([[gain(m,q0,k,o)[1] for o in O] for k in K]);i=np.unravel_index(Z.argmax(),Z.shape);far=Z[(abs(K-150)>40)];print('template %d K: best K2 %.0f shift %.0f strength %.3f gain %.0f | best elsewhere (K2 away from 150) %.0f | typical scatter %.1f'%(T,K[i[0]],O[i[1]],gain(m,q0,K[i[0]],O[i[1]])[0],Z.max(),far.max(),far.std()))
