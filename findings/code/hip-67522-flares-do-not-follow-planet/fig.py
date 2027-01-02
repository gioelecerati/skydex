import numpy as np,sys
from blind import *
D=sys.argv[1]
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':12})
old=[(.0259,.048,1),(.0624,.012,1),(.0565,.003,1),(.6129,.005,0),(.8122,.011,0),(.0174,.010,0),(.0305,.024,0),(.0580,.006,0),(.0410,.008,0),(.7302,.005,0),(.9492,.005,0),(.1134,.003,0),(.2006,.004,0),(.1515,.049,0),(.0453,.004,0)]
new=[(2461101.583,.0071,1),(2461110.339,.0042,1),(2461118.823,.0554,1),(2461122.231,.0042,0),(2461122.322,.0096,1),(2461132.217,.0044,0),(2461134.449,.0048,1),(2461135.051,.0060,1),(2461136.144,.0095,0),(2461136.246,.0063,0)]
fig,ax=plt.subplots(figsize=(10,5));ax.axvspan(0,.2,color='#e1e0d9',alpha=.7,lw=0);ax.text(.1,2.62,'claimed phases\n(0 to 0.2)',ha='center',va='center',fontsize=10.5,color='#52514e')
for y,S,c in((1.8,[(p,a,1) for p,a,_ in old],'#2a78d6'),(.8,[(((t-T0)/P)%1,a,q) for t,a,q in new],'#eb6834')):
    S=sorted(S);last=[]
    for p,a,q in S:
        l=0
        while any(abs(p-u)<.021 and v==l for u,v in last):l+=1
        last.append((p,l));ax.plot(p,y+l*.15-.1,'o',ms=11,mfc=c if q else 'white',mec=c,mew=2)
ax.set_yticks([1.8,.8],['Published flares\n2019 to 2024\n11 of 15 in the band','New flares\n2026\n1 of 10 in the band']);ax.set_ylim(.3,2.9);ax.set_xlim(-.02,1);ax.set_xlabel('Position of planet b along its orbit (0 = in front of the star)');ax.set_title('New flares of HIP 67522 do not follow its planet',loc='left',fontsize=15,pad=12)
for s in('top','right','left'):ax.spines[s].set_visible(False)
ax.tick_params(left=False);ax.text(.995,.34,'Open circles: likely flares, less certain',ha='right',fontsize=10,color='#52514e')
plt.tight_layout();plt.savefig('chart.png',dpi=150);plt.close()
fig,ax=plt.subplots(2,5,figsize=(14,5.6));R={}
for s in(101,102):t,f,b,x,y=load(s);R[s]=(t,)+detrend(t,f/model(t))
for A,(e,a,q) in zip(ax.flat,new):
    t,r,sd=R[101 if e<2461126 else 102];m=(t>e-.06)&(t<e+.1);A.plot((t[m]-e)*24,r[m]*100,'.-',c='#eb6834',ms=5,lw=.8);ph=((e-T0)/P)%1;A.set_title(f'phase {ph:.2f}'+('' if q else ' (likely)')+(', in the band' if ph<.2 else ''),fontsize=11);A.axhline(0,c='#c3c2b7',lw=1);[A.spines[s].set_visible(False) for s in('top','right')]
for A in ax[1]:A.set_xlabel('hours from peak')
for A in ax[:,0]:A.set_ylabel('extra light (%)')
plt.suptitle('Ten flares of HIP 67522 seen by TESS in March and April 2026',x=.01,ha='left',fontsize=15);plt.tight_layout();plt.savefig('flares.png',dpi=130)
from PIL import Image
for n in('chart','flares'):Image.open(n+'.png').convert('RGB').save(f'{D}/{n}.webp',quality=82)
