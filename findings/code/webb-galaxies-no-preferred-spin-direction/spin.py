import sys,os,subprocess,numpy as np,sep,time
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates
B='https://s3.amazonaws.com/grizli-v2/JwstMosaics/v7/'
def get(f):
    o='mos/'+f[:-3]; os.makedirs(os.path.dirname(o),exist_ok=True)
    if not os.path.exists(o): subprocess.run(f'curl -s {B}{f} | gzip -dc > {o}.p && mv {o}.p {o}',shell=True,check=True)
    return o
S=64; sep.set_extract_pixstack(20000000); sep.set_sub_object_limit(20000)
def run(name,files):
    ps=[subprocess.Popen([sys.executable,__file__,'get',f]) for f in files]; [p.wait() for p in ps]
    H=[fits.open(get(f),memmap=True) for f in files]; ims=[]
    h=H[0][0].header; w=WCS(h); px=abs(w.wcs.cd[0,0] if w.wcs.has_cd() else w.wcs.cdelt[0]*w.wcs.get_pc()[0,0])*3600
    b=max(1,round(.04/px)); print(name,H[0][0].data.shape,'pix %.3f'%px,'bin',b,'PA',w.wcs.cd if w.wcs.has_cd() else w.wcs.get_pc(),flush=True)
    for x in H:
        d=x[0].data; ny,nx=[q//b*b for q in d.shape]
        out=np.zeros((ny//b,nx//b),'f4')
        for i in range(0,ny,2000*b):
            q=np.asarray(d[i:min(ny,i+2000*b),:nx],'f4'); out[i//b:(i+len(q))//b]=q.reshape(len(q)//b,b,nx//b,b).mean((1,3)) if b>1 else q
        ims.append(out)
    m=ims[0].shape; assert all(i.shape==m for i in ims),[i.shape for i in ims]
    # detection on sum, normalised by noise; tiles
    rec=[];st=[]
    good=np.all([i!=0 for i in ims],0)
    nz=[]
    for i in ims:
        v=i[good][::997]; nz.append(1.4826*np.median(np.abs(v-np.median(v))))
    det=sum(i/n for i,n in zip(ims,nz)); det[~good]=0
    T=3000;O=100
    for y in range(0,m[0],T):
        for x in range(0,m[1],T):
            y0,y1,x0,x1=max(0,y-O),min(m[0],y+T+O),max(0,x-O),min(m[1],x+T+O)
            a=det[y0:y1,x0:x1].copy(order='C'); g=good[y0:y1,x0:x1]
            if g.sum()<1e4: continue
            bk=sep.Background(a,mask=~g,bw=128,bh=128); a-=bk.back(); 
            try: o,seg=sep.extract(a,2.0,err=bk.globalrms,mask=~g,minarea=40,deblend_cont=.01,segmentation_map=True)
            except Exception as e: print(e); continue
            r50,_=sep.flux_radius(a,o['x'],o['y'],6*o['a'],.5,subpix=1)
            for k in range(len(o)):
                q=o[k]; X=q['x']+x0; Y=q['y']+y0
                if not(x<=X<x+T and y<=Y<y+T): continue
                if r50[k]<5 or q['npix']<250 or q['b']/q['a']<.35: continue
                ix,iy=int(round(X)),int(round(Y))
                if ix<S or iy<S or ix>=m[1]-S or iy>=m[0]-S: continue
                lx,ly=ix-x0,iy-y0
                if lx<S or ly<S or lx>=a.shape[1]-S or ly>=a.shape[0]-S: continue
                sg=seg[ly-S:ly+S+1,lx-S:lx+S+1]
                if (~g[ly-S:ly+S+1,lx-S:lx+S+1]).mean()>.02: continue
                mk=(sg!=0)&(sg!=k+1)
                ra,de=w.wcs_pix2world((X+.5)*b-.5,(Y+.5)*b-.5,0)
                rec.append((ra,de,X,Y,q['flux'],q['a'],q['b'],q['theta'],r50[k],q['npix'],bk.globalrms))
                st.append(np.stack([i[iy-S:iy+S+1,ix-S:ix+S+1]/n for i,n in zip(ims,nz)]+[mk.astype('f4')]).astype('f2'))
    np.savez('st_'+name+'.npz',rec=np.array(rec),st=np.array(st)); print(name,len(rec),flush=True)
    for f in files: os.remove('mos/'+f[:-3])
F={'gds':'gds-grizli-v7.2','gdn':'gdn-grizli-v7.4','ceers':'ceers-full-grizli-v7.4','cosE':'primer-cosmos-east-grizli-v7.4','cosW':'primer-cosmos-west-grizli-v7.4','udsN':'primer-uds-north-grizli-v7.2','udsS':'primer-uds-south-grizli-v7.2','ceerspar':'ceers-par-grizli-v7.5','nep':'jwst-nep-tdf-nrc-grizli-v7.5'}
if __name__=='__main__':
    if sys.argv[1]=='get': get(sys.argv[2])
    else:
        for n in sys.argv[1:]:
            t=time.time(); run(n,[F[n]+f'-{b}-clear_drc_sci.fits.gz' for b in ('f150w','f200w')]); print(n,'%.0fs'%(time.time()-t),flush=True)
