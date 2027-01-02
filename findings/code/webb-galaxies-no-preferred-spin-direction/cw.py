# COSMOS-Web: fetch one tile, resample 30 -> 40 mas, then the same detection as spin.py
import sys,os,subprocess,numpy as np,time
from astropy.io import fits
import spin
from scipy.ndimage import affine_transform
U='https://cosmos2025.iap.fr/data/nircam/extensions/'
def fetch(t,b):
    f=f'mosaic_nircam_{b}_COSMOS-Web_30mas_{t}_v1.0_sci.fits.gz';o=f'mos/cw_{t}_{b}.fits'
    subprocess.run(f'curl -s -f --retry 4 {U}{f} | gzip -dc > {o}',shell=True,check=True)
    h=fits.open(o,memmap=True);k=0 if h[0].data is not None else 1;d=h[k].data;H=h[k].header;s=4/3;ny,nx=int(d.shape[0]/s)-2,int(d.shape[1]/s)-2;out=np.zeros((ny,nx),'f4')
    for a in range(0,ny,1500):
        e=min(ny,a+1500);y0=int(a*s);y1=min(d.shape[0],int(e*s)+3);q=np.nan_to_num(np.asarray(d[y0:y1],'f4'));v=affine_transform(q,[s,s],offset=[a*s+(s-1)/2-y0,(s-1)/2],output_shape=(e-a,nx),order=1);v[affine_transform((q==0).astype('f4'),[s,s],offset=[a*s+(s-1)/2-y0,(s-1)/2],output_shape=(e-a,nx),order=1)>0]=0;out[a:e]=v
    G=fits.Header();
    for c in('CTYPE1','CTYPE2','CRVAL1','CRVAL2','LONPOLE','LATPOLE','RADESYS'):
        if c in H:G[c]=H[c]
    from astropy.wcs import WCS
    w=WCS(H);m=w.pixel_scale_matrix*s
    for i in(0,1):
        G[f'CRPIX{i+1}']=(H[f'CRPIX{i+1}']-.5)/s+.5
        for j in(0,1):G[f'CD{i+1}_{j+1}']=m[i,j]
    h.close();os.remove(o);fits.PrimaryHDU(out,G).writeto(f'mos/c_{t}_{b}.fits',overwrite=True);print(t,b,d.shape if 0 else out.shape,'det',np.sign(np.linalg.det(m)),flush=True)
if __name__=='__main__':
    os.makedirs('mos',exist_ok=True)
    if sys.argv[1]=='f':fetch(*sys.argv[2:])
    else:
        for t in sys.argv[1:]:
            T=time.time();P=[subprocess.Popen([sys.executable,__file__,'f',t,b]) for b in('f150w','f277w')]
            if any(p.wait() for p in P):print('FAIL',t,flush=True);continue
            print(t,'fetched %.0f'%(time.time()-T),flush=True)
            try:spin.run('cw'+t,[f'c_{t}_{b}.fits.gz' for b in('f150w','f277w')])
            except Exception as e:print('ERR',t,e,flush=True)
            print(t,'done %.0f'%(time.time()-T),flush=True)
