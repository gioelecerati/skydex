import numpy as np,sys,subprocess,os
from scipy.ndimage import zoom
from concurrent.futures import ThreadPoolExecutor as E
W='./';env=dict(os.environ,LD_LIBRARY_PATH='ROOT_LIB')
def pic(s,bg):
    im=np.nan_to_num(s[:2].astype('f4')).sum(0);im[s[2]>0]=0
    im=zoom(im,2,order=1);hi=np.percentile(im[64:194,64:194],99.5);im=np.arcsinh(np.clip(im,0,hi)/(hi*.1))/np.arcsinh(10);return (im*255).astype('u1')[:257,:257]
def job(a):return subprocess.run(['./ganalyzer_rebuild','257'],input=b''.join(np.pad(p,((0,257-p.shape[0]),(0,257-p.shape[1]))).tobytes() for p in a),stdout=subprocess.PIPE,env=env,check=True).stdout
lim=int(os.environ.get('LIM',0))
for n in sys.argv[1:]:
    z=np.load(W+f'st_{n}.npz');rec,st=z['rec'],z['st'];ix=np.where((rec[:,6]/rec[:,5]>.5)&(rec[:,8]>6))[0]
    if lim:ix=ix[:lim]
    with E(4) as ex:o=b''.join(ex.map(lambda q:job([pic(st[i],0) for i in q]),np.array_split(ix,max(4,len(ix)//250))))
    f=np.zeros((len(rec),4),'f4');f[ix]=np.frombuffer(o,'f4').reshape(-1,4);np.save(f'gz_{n}.npy',f);a,b=f[:,0]*(f[:,1]>=30),f[:,2]*(f[:,3]>=30)
    k=lambda x:((x>=.35).sum(),(x<=-.35).sum());c=(a*b<0)&(abs(a)>=.35)&(abs(b)>=.35);print(n,len(ix),'orig',k(a),'mirror',k(b),'consistent',k(a*c),flush=True)
