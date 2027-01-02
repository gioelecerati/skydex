"""Longer fits from the best start; and the orbit in the opposite direction with the same grid of starts as the normal one."""
from joint import *
def quickr(a):
    D=Data();lam,w,es,P=a;b=align([1.7,.85,.5,nb.PB,0,es,84.77,180.,P,.0666*np.cos(w),.0666*np.sin(w),lam,95.3,140,-4.56,0],D);r=res(b,D,'TV');return min(np.sum(np.minimum(r**2,400)),1e9),b
def job2(a):
    t,use,hold,x0,it=a;D=Data();return (t,*fit(D,x0,use,hold,it=it))
if __name__=='__main__':
    D=Data();b=np.loadtxt('c_joint.csv',delimiter=',')
    with mp.Pool(8) as p:
        a=p.map_async(job2,[('all, without the faint star','TVS',{},b,5),('all, with the faint star','TVSK',{},b,5),('tilt between orbits 0','TVSK',dict(dnode=0.,i_out=b[6]),b,4)],chunksize=1)
        Q=sorted(p.map(quickr,[(l,w,es,P) for l in range(0,360,30) for w in np.arange(0,6.2,np.pi/3) for es in(-.003,.003) for P in(55.33,55.37,55.41)],chunksize=6),key=lambda r:r[0])
        c=p.map(job2,[('opposite direction','TVS',{},x,3) for _,x in Q[:5]],chunksize=1);R=a.get()
    for r in R+sorted(c,key=lambda r:r[2])[:2]:show(*r,D)
    q,e=R[1][1],R[1][3];np.savetxt('c_joint.csv',[q],delimiter=',');i,j=np.radians(q[6]),np.radians(q[12]);print('tilt between the orbits %.2f'%np.degrees(np.arccos(np.cos(i)*np.cos(j)+np.sin(i)*np.sin(j)*np.cos(np.radians(q[7])))))
    _,mid,_=model(q,D);d=(D.tm-mid-q[15])*86400;s=D.cy%2==1;print('scatter of the deep eclipses %.1f s, shallow %.1f s'%(d[~s].std(),d[s].std()))
