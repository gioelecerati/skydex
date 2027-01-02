# planted flares: recovery inside and outside phase 0-0.2, new sectors and old; template fast rise, exp decay
import numpy as np
from blind import *
rng=np.random.default_rng(3)
def tpl(t,tp,a,fw):
    x=(t-tp)/fw;return a*np.where(x<-1,0,np.where(x<0,1+x,np.exp(-x*1.2)))
for s in(11,38,64,101,102):
    t,f,b,x,y=load(s);f=f/model(t);o={}
    for rep in range(12):
        tp=rng.choice(t,18,replace=False);tp=tp+rng.uniform(-1,1,18)*1e-3;a=np.tile([.004,.006,.010],6);g=f.copy();fw=rng.uniform(.006,.03,18)
        for p_,a_,w_ in zip(tp,a,fw):g+=tpl(t,p_,a_,w_)
        r,sd=detrend(t,g);c=np.array([q[0] for q in find(t,r,sd)])
        for p_,a_ in zip(tp,a):
            w=((p_-T0)/P)%1<.2;o.setdefault((a_,w),[]).append(abs(c-p_).min()<.02)
    print(s,{f'{k[0]*1e3:.0f}ppt '+('in' if k[1] else 'out'):'%.2f (%d)'%(np.mean(v),len(v)) for k,v in sorted(o.items())})
