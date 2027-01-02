"""Own three-body fit of TIC 84231171: eclipse times of the finding, Gaia's speeds of the bright star, Gaia's single positions and (switch K) the swing of the faint star. No assumed mass."""
import numpy as np,pandas as pd,multiprocessing as mp,sys
from scipy.optimize import least_squares
import nb,ap
NM='mA mB mC Pin ecosw esinw i_in dnode Pout eco eso lam i_out Om V0 dT'.split()
SC=np.array([.05,.02,.02,1e-6,2e-4,5e-4,.5,1,.01,.005,.005,.5,1,3,.5,1e-5])
class Data:
    def __init__(s):
        e=pd.read_csv('entry/etv_times.csv').sort_values('t_mid_bjd_tdb');s.cy=(2*e.epoch+(e.eclipse_type=='secondary')).to_numpy();s.tm=e.t_mid_bjd_tdb.to_numpy()-2457000;s.te=np.hypot(e.t_err_d.to_numpy(),2/86400)
        r=pd.read_csv('d/a.EPOCH_PARAMETERS_RVS_SINGLE');r=r[(r.rv_validity_flag==True)&(r.outlier_status==0)];s.tv=r.obs_time_rv.to_numpy()+r.obs_time_bary_corr.to_numpy()/8.64e13-1802.5;s.v=r.radial_velocity.to_numpy();s.ve=np.hypot(r.radial_velocity_error.to_numpy(),1.)
        D=ap.load('a');s.tg=(D[:,0]+7.5)*365.25-1802.5;s.su,s.cu,s.pf=np.sin(D[:,1]),np.cos(D[:,1]),D[:,2];s.y=D[:,3];yr=D[:,0];s.X=np.c_[s.su,s.cu,s.su*yr,s.cu*yr];s.ye=D[:,4]
        A=np.c_[s.X,s.pf];j=.05
        for _ in range(20):w=1/np.hypot(s.ye,j);q=np.linalg.lstsq(A*w[:,None],s.y*w,rcond=None)[0];z=(s.y-A@q)*w;j*=(np.median(abs(z))*1.48)**1.
        s.j0=j;s.ye=np.hypot(s.ye,.06);s.ok=abs(z)<5;s.t=np.r_[s.tv,s.tg]
def model(q,D,n=64):m=q[:3];return nb.run(m,nb.start(m,*q[3:14]),D.t-q[15],D.cy,n=n)
SHARE=.05   # share of star Ab in Gaia's light; the third star is dark
def res(q,D,use='TVS',full=False,n=64):
    N=sum(dict(T=len(D.tm),V=len(D.v),S=len(D.tg),K=1)[k] for k in use)
    if min(q[0],q[1])<.05 or q[2]<0 or np.hypot(q[9],q[10])>.9 or np.hypot(q[4],q[5])>.5:return np.full(N,1e3)
    o,mid,sep=model(q,D,n);nv=len(D.tv);R={};R['T']=(D.tm-mid-q[15])/D.te
    if not np.isfinite(R['T']).all():return np.full(N,1e3)
    R['V']=(D.v-o[:nv,11]*nb.AUD-q[14])/D.ve;g=o[nv:];f=SHARE;No=(1-f)*g[:,0]+f*g[:,3];E=(1-f)*g[:,1]+f*g[:,4];A=np.c_[D.X,D.pf+D.cu*No+D.su*E];w=D.ok/D.ye;c=np.linalg.lstsq(A*w[:,None],D.y*w,rcond=None)[0];R['S']=(D.y-A@c)*w
    k0=(2*np.pi/q[3]*nb.GG*(q[0]+q[1]))**(1/3)*nb.AUD*np.sin(np.radians(q[6]))/(q[0]+q[1]);R['K']=np.array([(k0*q[0]-148.1)/(13. if k0*q[0]>148.1 else 24.)]);x=np.concatenate([R[k] for k in use]);return (x,R,c,k0) if full else x
def align(q,D):
    q=np.array(q,float);se=D.cy%2;n=D.cy//2+se*nb.PH
    for _ in range(6):
        _,mid,_=model(q,D)
        if not np.isfinite(mid).all():return q
        w=1/D.te;c=np.linalg.lstsq(np.c_[np.ones(len(n)),n,se]*w[:,None],(D.tm-mid-q[15])*w,rcond=None)[0];q[15]+=c[0];q[3]+=c[1];q[4]-=c[2]*np.pi/2/nb.PB
    return q
def fit(D,x0,use,hold={},it=2,NF=14):
    b=np.array(x0,float)
    for k,v in hold.items():b[NM.index(k)]=v
    b=align(b,D);j=[i for i in range(16) if NM[i] not in hold];c0=b[j].copy()
    def f(z):q=b.copy();q[j]=c0+(z-100)*SC[j];return np.r_[res(q,D,use),(q[6]-84.77)/.3,q[7]/20.,(q[12]-85)/15]
    for _ in range(it):r=least_squares(f,np.full(len(j),100.),diff_step=1e-3,max_nfev=NF,x_scale=1.);c0=c0+(r.x-100)*SC[j]
    b[j]=c0;e=np.zeros(16);e[j]=np.sqrt(np.diag(np.linalg.pinv(r.jac.T@r.jac)))*SC[j];return b,2*r.cost,e
def show(t,q,c,e,D):
    _,R,l,k0=res(q,D,full=True);print('%s: misfit %.1f | times %.1f/%d (scatter %.1f s) speeds %.1f/%d positions %.1f/%d | K1 %.2f K2 %.1f parallax %.3f'%(t,c,(R['T']**2).sum(),len(R['T']),np.std(R['T']*D.te)*86400,(R['V']**2).sum(),len(R['V']),(R['S']**2).sum(),int(D.ok.sum()),k0*q[1],k0*q[0],l[4]));print('   ',' '.join('%s %.5f+-%.5f'%z for z in zip(NM,q,e)),flush=True)
def job(a):
    t,use,hold,x0=a;D=Data();return (t,*fit(D,x0,use,hold))
def quick(a):
    D=Data();lam,w,es,P=a;b=align([1.7,.85,.5,nb.PB,0,es,84.77,0.2,P,.0666*np.cos(w),.0666*np.sin(w),lam,84.7,140,-4.56,0],D);r=res(b,D,'TV')
    return min(np.sum(np.minimum(r**2,400)),1e9),b
if __name__=='__main__':
    D=Data();print('positions: extra noise without orbit %.3f mas, kept %d of %d'%(D.j0,D.ok.sum(),len(D.tg)))
    with mp.Pool(8) as p:
        Q=sorted(p.map(quick,[(l,w,es,P) for l in range(0,360,30) for w in np.arange(0,6.2,np.pi/3) for es in(-.003,.003) for P in(55.33,55.37,55.41)],chunksize=6),key=lambda r:r[0]);print('grid',[(round(float(c)),round(float(b[11])),round(float(np.degrees(np.arctan2(b[10],b[9])))),b[5],b[8]) for c,b in Q[:8]],flush=True)
        S=sorted(p.map(job,[('from the grid','TV',{},b) for c,b in Q[:8]],chunksize=1),key=lambda r:r[2])
        for r in S[:3]:show(*r,D)
        b=S[0][1];np.savetxt('c_start.csv',[b],delimiter=',')
        L=[(t,u,h,[*b[:13],o,*b[14:]]) for t,u,h,o in(('times speeds positions, node 140','TVS',{},140.),('same, node 320','TVS',{},320.),('with swing of the faint star','TVSK',{},140.),('no third star','TVS',dict(mC=1e-6),140.),('mass of star Aa held at 1.727','TVS',dict(mA=1.727),140.))]
        L.append(('outer orbit the other way','TVS',{},[*b[:7],180.,*b[8:12],180-b[12],*b[13:]]))
        R=p.map(job,L,chunksize=1)
    for r in R:show(*r,D)
    np.savetxt('c_joint.csv',[R[2][1]],delimiter=',')
