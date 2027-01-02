"""Swing of the faint star Ab: best value, visits drawn again, scrambled visits, planted star, other templates, rotation and filters."""
import numpy as np,multiprocessing as mp,spec,faint,sys
from scipy.optimize import minimize_scalar
from spec import *
from tmpl import tmpl,L
G=-4.56;KS=np.arange(-250,251,10.)
def best(F,W,i=None,T=4834,v=21.,off=None,free=True,lohi=(60,260),kk=kk):
    """K2 by maximum gain; the bright star's own orbit is fitted first on the same visits"""
    ss=(spec.s_,spec.c_,spec.d_) if i is None else (spec.s_[i],spec.c_[i],spec.d_[i]);vf=lambda q:vel(q,*ss);a=minimize(lambda q:one(vf([*q,0])[0],F,W)[0]/SC,(75.9,-7.8,9.9),method='Nelder-Mead',options=dict(xatol=.01,fatol=.05)).x
    m=tmpl(T,v,kk);f=lambda k:faint.gain(m,a,k,G if off is None else off,F=F,W=W,rel=vf([*a,k]));K=np.arange(lohi[0],lohi[1]+1,10.);z=[f(k)[1] for k in K];j=int(np.argmax(z));r=minimize_scalar(lambda k:-f(k)[1],bounds=(K[j]-10,K[j]+10),method='bounded');return r.x,-r.fun,f(r.x)[0],a[0],np.hypot(a[1],a[2])
SC=faint.SC
def job(a):
    kind,i=a;R=np.random.default_rng(i)
    if kind=='again':k=R.integers(0,len(t),len(t));return kind,best(F[k],W[k],k)
    if kind=='null':  # the faint star's speeds dealt to the wrong visits
        p=R.permutation(len(t));m=tmpl(4834,21.,kk);A,B=vel([*B0[3:4],B1[0],B1[1],0]);z=[];
        for K in KS[abs(KS)>=60]:vA,vB=vel([B0[3],*B1,K]);z.append(faint.gain(m,None,0,G,F=F,W=W,rel=(vA,vB[p]))[1])
        return kind,(max(z),)
    if kind in('plant','none'):
        vA,vB=vel([B0[3],*B1,150.]);m=tmpl(4834,21.,kk);s=B0[2] if kind=='plant' else 0.;_,x=one(vA,F-B0[2]*m*ph(vB+G),W);f=x*ph(vA)+s*m*ph(vB+G)+np.sqrt(SC/2/W)[:,None]*(R.normal(size=F.shape)+1j*R.normal(size=F.shape));return kind,best(f,W)
B0=best(F,W);a=fit1();B1=a.x[1:]
if __name__=='__main__':
    print('K2 %.1f gain %.1f strength %.4f K1 %.2f slow %.2f'%B0)
    for T in L:print('  template %d K: K2 %.1f gain %.1f strength %.3f'%(T,*best(F,W,T=T)[:3]))
    for v in(5.,21.,35.,50.):print('  rotation %.0f: K2 %.1f gain %.1f strength %.3f'%(v,*best(F,W,v=v)[:3]))
    for o in(-25,-15,-10,-4.56,0,5,15):print('  template shift %.1f: K2 %.1f gain %.1f'%(o,*best(F,W,off=o)[:2]))
    full=np.fft.rfft(X,axis=1);q=np.arange(full.shape[1])
    for lo,hi in((5,250),(8,250),(16,250),(20,250),(12,120),(12,400)):h=(q>=lo)&(q<=hi);spec.kk=q[h];faint.kk=q[h];print('  filter %d to %d: K2 %.1f gain %.1f strength %.3f'%(lo,hi,*best(full[:,h],W,kk=q[h])[:3]))
    spec.kk=kk
    with mp.get_context('fork').Pool(8) as p:R=p.map(job,[('again',i) for i in range(200)]+[('null',i) for i in range(400)]+[('plant',i) for i in range(60)]+[('none',i) for i in range(60)],chunksize=5)
    g=lambda k:np.array([r[1] for r in R if r[0]==k]);x=g('again');print('visits drawn again: K2 median %.1f, 16-84%% %.1f to %.1f; K1 %.2f +- %.2f; strength %.3f +- %.3f'%(*np.percentile(x[:,0],[50,16,84]),x[:,3].mean(),x[:,3].std(),x[:,2].mean(),x[:,2].std()))
    i=1.036149e-7*2.12747631*(x[:,3]+x[:,0])**2/np.sin(np.radians(84.77))**3;mA,mB=i*x[:,0],i*x[:,3];k=x[:,0]>70
    i0=1.036149e-7*2.12747631*(B0[3]+B0[0])**2/np.sin(np.radians(84.77))**3;print('masses of the two eclipsing stars: %.2f (%.2f to %.2f) and %.3f (%.3f to %.3f); ratio %.3f (%.3f to %.3f)'%(i0*B0[0],*np.percentile(mA,[16,84]),i0*B0[3],*np.percentile(mB,[16,84]),B0[3]/B0[0],*np.percentile(x[:,3]/x[:,0],[16,84])));np.savetxt('c_again.csv',x,delimiter=',',fmt='%.4f')
    x=g('null')[:,0];print('speeds dealt to wrong visits, best gain over all K2: median %.1f 95%% %.1f most %.1f; as good as real: %d of %d'%(np.median(x),np.percentile(x,95),x.max(),(x>=B0[1]).sum(),len(x)))
    x=g('plant');print('planted at 150: K2 %.1f +- %.1f gain %.1f +- %.1f'%(np.median(x[:,0]),x[:,0].std(),x[:,1].mean(),x[:,1].std()));x=g('none');print('nothing planted: gain mean %.1f most %.1f'%(x[:,1].mean(),x[:,1].max()))
    m=tmpl(4834,21.,kk);np.savetxt('c_scan.csv',[(k,faint.gain(m,a.x,k,G)[1]) for k in np.arange(-250,251,5.)],delimiter=',',fmt='%.3f',header='K2,gain',comments='')
