import numpy as np,glob,os,json
from scipy.stats import binomtest
F=['gds','udsN','udsS','gdn','ceers','ceerspar','nep','cosE','cosW'];C=sorted(x[5:-4] for x in glob.glob('st_cw*.npz') if os.path.exists('ft_'+x[3:-4]+'.npy') or True)
C=[c for c in ['cw'+a+str(i) for a in 'AB' for i in range(1,11)] if os.path.exists(f'ft_{c}.npy')];A=F+C;S3=F[:3]
from score import M,X
R={n:np.load(f'st_{n}.npz')['rec'] for n in A};o={n:np.load(f'ft_{n}.npy') for n in A};q=np.load('scores.npz');Q={n:q[n] if n in q.files else M.predict_proba(X(o[n],R[n]))[:,1] for n in A}
con={n:(np.sign(o[n][:,3])==np.sign(o[n][:,0]))&(np.sign(o[n][:,5])==np.sign(o[n][:,0])) for n in A}
from scipy.spatial import cKDTree
def ded(pick):
    out={};acc=[]
    for n in A:
        r=R[n];c=np.cos(np.radians(np.median(r[:,1])));s=pick[n].copy();P=np.c_[r[:,0]*c,r[:,1]]
        for m,a in acc:
            if abs(np.median(a[:,0])-np.median(r[:,0]))>2:continue
            D,_=cKDTree(np.c_[a[:,0]*c,a[:,1]]).query(P);s&=~(D*3600<.8)
        acc.append((n,r[pick[n]]));out[n]=s
    return out
rows=[];res={}
for t,c in(('broad',lambda n:abs(o[n][:,0])>.2),('clean',lambda n:con[n]&(abs(o[n][:,0])>.2)&(Q[n]>.12)),('strictest',lambda n:con[n]&(abs(o[n][:,0])>.35)&(Q[n]>.25))):
    k=ded({n:c(n) for n in A});cnt=lambda ns:(int(sum((o[n][k[n],0]<0).sum() for n in ns)),int(sum(k[n].sum() for n in ns)))
    print('##',t);T={}
    for l,ns in [(n,[n]) for n in F]+[('COSMOS-Web',C),('ALL',A),('all but GOODS-S',A[1:]),('south',S3),('north',A[3:])]:
        a,b=cnt(ns);T[l]=(a,b-a);print('  %-16s CW %d CCW %d %.3f +- %.3f'%(l,a,b-a,a/b,.5/b**.5))
    (a,b),(x,y)=cnt(S3),cnt(A[3:]);h=((a-b/2)-(x-y/2))/(b+y);e=.5/(b+y)**.5;aa,bb=cnt(A);pl=aa/bb-.5;a2,b2=cnt(A[1:]);pn=a2/b2-.5;e2=.5/b2**.5;print('  axis version %.4f +- %.4f ; plain %.4f ; other fields only plain %.4f +- %.4f'%(h,e,pl,pn,e2))
    for f in(.35,.6,.8):ex=.1*f*.9;print('    if %.0f%% real: expect %.3f -> plain rejected at %.1f, axis at %.1f sigma'%(100*f,ex,(ex-pl)/e,(ex-h)/e))
    res[t]=T
    for n in A:
        for i in np.where(k[n])[0]:
            if t=='clean':rows.append((n,*R[n][i,:2],'CW' if o[n][i,0]<0 else 'CCW',abs(o[n][i,0]),Q[n][i]))
json.dump(res,open('res.json','w'));open('entry/spirals.csv','w').write('field,ra_deg,dec_deg,direction,strength,spiral_score\n'+''.join('%s,%.6f,%.6f,%s,%.3f,%.3f\n'%r for r in rows))
