import numpy as np
from det import *
k=np.load('key.npy');G={**{i:'sure' for i in(2,3,5,6,7,8,9,10,16,17,18,19,20,26,28,29,30)},**{i:'likely' for i in(0,13,14,21,23,27)},**{i:'weak' for i in(1,11,15,22,24)},**{i:'no' for i in(4,12,25)}}
for i in np.argsort(k[:,1]):
    s,t,a,n=k[i];print(int(s),'%.3f amp %.4f n %d phase %.3f phase_c %.3f'%(t,a,n,((t-T0)/P)%1,((t-2458602.50256)/14.334892)%1),i,G[i],'PUB' if min(abs(np.array(OLD)-t))<.03 else '')
for S in((11,38,64),(101,102)):
    w=tot=0
    for s in S:
        t=load(s)[0];p=((t-T0)/P)%1;w+=(p<.2).sum()/720;tot+=len(t)/720
    print(S,'days in 0-0.2: %.2f of %.2f = %.3f'%(w,tot,w/tot))
