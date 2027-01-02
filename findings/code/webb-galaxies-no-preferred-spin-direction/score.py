import numpy as np,glob,sys
from sklearn.ensemble import HistGradientBoostingClassifier as H
from sklearn.model_selection import cross_val_predict
L=np.loadtxt('shamir.txt');L=L[L[:,0]<=263]
def X(o,rec): 
    c=(np.sign(o[:,3])==np.sign(o[:,5])); return np.c_[np.abs(o[:,0]),o[:,1],np.log(o[:,2]+1e-3),np.minimum(abs(o[:,3]),abs(o[:,5]))*np.where(c,1,-1),np.log(o[:,4]+1e-3),np.log(o[:,6]+1e-3),o[:,7],np.log(np.maximum(o[:,8],.1)),o[:,9],o[:,10]]
N=[n for n in ('gds','gdn','ceers','ceerspar','nep','cosE','cosW','udsN','udsS') if glob.glob(f'ft_{n}.npy')]
D={n:(np.load(f'st_{n}.npz')['rec'],np.load(f'ft_{n}.npy')) for n in N}
rec,o=D['gds'];d=np.hypot((L[:,None,1]-rec[None,:,0])*.8846,L[:,None,2]-rec[None,:,1])*3600;y=d.min(0)<.6;lab=np.where(L[d.argmin(0),0]<=105,1,-1)
fp=(rec[:,0]>53.0188)&(rec[:,0]<53.2184)&(rec[:,1]>-27.9145)&(rec[:,1]<-27.7292)
mk=lambda:H(max_iter=60,max_depth=3,learning_rate=.08,min_samples_leaf=25,random_state=0)
p=cross_val_predict(mk(),X(o,rec)[fp],y[fp],cv=8,method='predict_proba')[:,1];P=np.zeros(len(o));P[fp]=p
M=mk().fit(X(o,rec)[fp],y[fp])
for c in (.08,.12,.18,.25): 
    k=fp&(P>c); q=k&y&(abs(o[:,0])>.1); print('cut',c,'picked',k.sum(),'of list',(k&y).sum(),'enrich %.1f'%((k&y).sum()/k.sum()/y[fp].mean()),'label agree %.3f'%(np.sign(o[q,0])==lab[q]).mean(),q.sum())
np.savez('scores.npz',gds=P,**{n:M.predict_proba(X(D[n][1],D[n][0]))[:,1] for n in N if n!='gds'})
