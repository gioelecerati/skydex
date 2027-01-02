"""How strong should the faint star's lines be? Light share near 860 nm from the finding's radii and temperatures."""
import numpy as np
B=lambda T:1/(np.exp(14388/.86/T)-1)
for T1,T2 in((7844,5220),(8086,5074),(7602,5366)):x=(.887/1.867)**2*B(T2)/B(T1);print('T %d and %d K: light share of the faint star %.3f'%(T1,T2,x/(1+x)))
x=.2899*(.09302/.19579)**2;print('from the finding\'s TESS brightness ratio: %.3f'%(x/(1+x)))
