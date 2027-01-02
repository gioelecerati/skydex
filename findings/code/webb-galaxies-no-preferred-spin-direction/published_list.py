import re,numpy as np
t=open('sh/main.tex').read(); L={}
for m in re.finditer(r'(?<![\d.])(\d{1,3}) & (5?3\.\d+) & (-27\.\d+)',t): int(m[1]) in L or L.__setitem__(int(m[1]),(float(m[2]),float(m[3])))
L[106]=(53.1279542,L[106][1]) if L[106][0]<10 else L[106]
n=np.array(sorted(L)); R=np.array([L[i] for i in n]); print(len(n),(n<=105).sum())
np.savetxt('shamir.txt',np.c_[n,R],fmt='%d %.7f %.7f')
d=np.hypot((R[:,None,0]-R[None,:,0])*np.cos(np.radians(27.8)),R[:,None,1]-R[None,:,1])*3600
for i in range(len(n)):
    for j in range(i+1,len(n)):
        if d[i,j]<4: print(n[i],n[j],'%.2f"'%d[i,j],'same' if (n[i]<=105)==(n[j]<=105) else 'OPPOSITE')
