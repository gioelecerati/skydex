"""Mass of star Aa held at a row of values, all else fitted: how much do times, speeds and positions (and the faint star's swing) care?"""
import joint;from joint import *
def lm(D,b,use,hold,rounds=3):
    b=np.array(b,float)
    for k,v in hold.items():b[NM.index(k)]=v
    b=align(b,D);j=[i for i in range(16) if NM[i] not in hold];c0=b[j].copy();sc=SC[j].copy()
    def f(z):q=b.copy();q[j]=c0+(z-100)*sc;return np.r_[res(q,D,use),(q[6]-84.77)/.3,q[7]/20.,(q[12]-85)/15]
    for _ in range(rounds):
        r=least_squares(f,np.full(len(j),100.),diff_step=1e-3,method='lm',max_nfev=170);c0=c0+(r.x-100)*sc
    b[j]=c0;return b,2*r.cost
def job(a):
    use,m,b=a;D=Data();h=dict(mA=m) if m else {};
    if m:b=np.array(b);b[1]*=(m/b[0])**.66;b[2]*=(m/b[0])**.66
    return (use,m,*lm(D,b,use,h))
if __name__=='__main__':
    D=Data();b=np.loadtxt('c_joint.csv',delimiter=',')
    with mp.Pool(8) as p:R=p.map(job,[('TVS',m,b) for m in(None,.9,1.1,1.3,1.5,1.7,1.9,2.2)],chunksize=1)
    for u,m,q,c in R:_,r,l,k0=res(q,D,full=True);print(u,m,'misfit %.2f'%c,'times %.1f speeds %.1f positions %.1f'%tuple((r[k]**2).sum() for k in 'TVS'),'mA %.3f mB %.3f mC %.3f K1 %.2f K2 %.1f e_out %.4f Pout %.4f i_out %.2f dnode %.2f e_in %.5f'%(*q[:3],k0*q[1],k0*q[0],np.hypot(q[9],q[10]),q[8],q[12],q[7],np.hypot(q[4],q[5])),flush=True)
    np.savetxt('c_mass.csv',[np.r_[c,q] for u,m,q,c in R],delimiter=',')
