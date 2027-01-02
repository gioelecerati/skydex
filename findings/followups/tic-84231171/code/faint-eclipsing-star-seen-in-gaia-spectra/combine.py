"""Mass ranges: motions alone (mass.py) and together with the swing of the faint star from the spectra (weigh.py, spread of the redrawn visits)."""
import numpy as np
from scipy.interpolate import CubicSpline
R=np.loadtxt('c_mass.csv',delimiter=',');R=R[1:];R=R[np.argsort(R[:,1])];m=R[:,1];x=np.linspace(.9,2.2,1301);c=CubicSpline(m,R[:,0])(x);B=CubicSpline(m,R[:,2])(x);C=CubicSpline(m,R[:,3])(x)
K=(2*np.pi/2.1275*2.959122e-4*(x+B))**(1/3)*1731.457*np.sin(np.radians(84.8))/(x+B)*x
a=np.loadtxt('c_again.csv',delimiter=',')[:,0];lo,md,hi=np.percentile(a,[16,50,84]);k=((K-148.1)/np.where(K<148.1,148.1-lo,hi-148.1))**2
def show(t,z):
    w=np.exp(-(z-z.min())/2);w=np.cumsum(w)/w.sum();p=[np.interp(q,w,x) for q in(.16,.5,.84)];i=z.argmin();f=lambda Y:' '.join('%.2f'%np.interp(v,x,Y) for v in(p[0],x[i],p[2]));print(t,'(16%%, best, 84%%) Aa %s | Ab %s | third %s | K2 %s | misfit at 1.718 above best: %.1f'%(f(x),f(B),f(C),' '.join('%.0f'%np.interp(v,x,K) for v in(p[0],x[i],p[2])),np.interp(1.718,x,z)-z.min()))
show('motions alone',c);show('motions and spectra',c+k)
