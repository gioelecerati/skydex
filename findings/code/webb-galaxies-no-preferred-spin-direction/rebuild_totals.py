import numpy as np,glob
from scipy.spatial import cKDTree
A=['gds','udsN','udsS','gdn','ceers','ceerspar','nep','cosE','cosW']+['cw'+a+str(i) for a in 'AB' for i in range(1,11)]
acc=[];T={};C={}
for n in A:
    r=np.load(f'./st_{n}.npz')['rec'];f=np.load(f'gz_{n}.npy');a,b=f[:,0]*(f[:,1]>=30),f[:,2]*(f[:,3]>=30);c=np.cos(np.radians(np.median(r[:,1])));P=np.c_[r[:,0]*c,r[:,1]];u=np.ones(len(r),bool)
    for m,z in acc:
        if abs(np.median(z[:,0])-np.median(r[:,0]))>2:continue
        u&=~(cKDTree(np.c_[z[:,0]*c,z[:,1]]).query(P)[0]*3600<.8)
    acc.append((n,r));x=abs(a)>=.35;y=abs(b)>=.35;g=x&y&(a*b<0)
    S=np.load(f'./ft_{n}.npy')[:,0];q=g&(abs(S)>.2)&u
    # slope>0 = clockwise? label check says agreement 14% with +1=ccw, so positive slope = clockwise
    T[n]=np.array([(a[x&u]>0).sum(),(a[x&u]<0).sum(),(b[y&u]>0).sum(),(b[y&u]<0).sum(),(a[g&u]>0).sum(),(a[g&u]<0).sum()]);C[n]=((np.sign(a[q])==-np.sign(S[q])).sum(),q.sum())
def sh(l,ns):
    t=sum(T[n] for n in ns);f=lambda i:'%d:%d %.3f+-%.3f'%(t[i],t[i+1],t[i]/(t[i]+t[i+1]),.5/(t[i]+t[i+1])**.5);print('%-12s as is %s | mirrored %s | both agree %s'%(l,f(0),f(2),f(4)))
sh('GOODS-S',A[:1]);sh('nine',A[:9]);sh('COSMOS-Web',A[9:]);sh('all',A);sh('all but GS',A[1:]);sh('south',A[:3]);sh('north',A[3:])
c=np.array(list(C.values())).sum(0);print('agree with our method on clear ones',c,c[0]/c[1])
