#include <TSpectrum.h>
#include <vector>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <cstdint>
using namespace std;typedef vector<float> V;
// out: slope, npeaks
static void gal(const uint8_t*im,int N,TSpectrum&sp,float&bs,float&bn,bool wrapLink){
 bs=bn=0;int h[256]={0};for(int i=0;i<N*N;i++)h[im[i]]++;
 double tot=N*(double)N,sum=0,sb=0,wb=0,best=-1;int th=0;for(int i=0;i<256;i++)sum+=i*(double)h[i];
 for(int i=0;i<256;i++){wb+=h[i];if(!wb)continue;double wf=tot-wb;if(!wf)break;sb+=i*(double)h[i];double d=sb/wb-(sum-sb)/wf,v=wb*wf*d*d;if(v>best){best=v;th=i;}}
 vector<char>f(N*N);for(int i=0;i<N*N;i++)f[i]=im[i]>th;
 int c=N/2,s0=-1;for(int r=0;r<8&&s0<0;r++)for(int y=c-r;y<=c+r&&s0<0;y++)for(int x=c-r;x<=c+r;x++)if(f[y*N+x]){s0=y*N+x;break;}
 if(s0<0)return;vector<int>st{s0},px;f[s0]=2;while(st.size()){int p=st.back();st.pop_back();px.push_back(p);int y=p/N,x=p%N;for(int a=-1;a<2;a++)for(int b=-1;b<2;b++){int Y=y+a,X=x+b;if(Y<0||X<0||Y>=N||X>=N)continue;if(f[Y*N+X]==1){f[Y*N+X]=2;st.push_back(Y*N+X);}}}
 int S=px.size();if(S<1000)return;vector<int>xs,ys;for(int p:px){xs.push_back(p%N);ys.push_back(p/N);}nth_element(xs.begin(),xs.begin()+S/2,xs.end());nth_element(ys.begin(),ys.begin()+S/2,ys.end());int mx=xs[S/2],my=ys[S/2];
 auto med=[&](double fx,double fy){int X=lround(fx),Y=lround(fy);uint8_t a[25];int n=0;for(int j=-2;j<3;j++)for(int i=-2;i<3;i++){int u=X+i,v=Y+j;if(u>=0&&v>=0&&u<N&&v<N)a[n++]=im[v*N+u];}if(!n)return 0.f;nth_element(a,a+n/2,a+n);return (float)a[n/2];};
 double lim=max(2.,.1*sqrt(S/M_PI));int ox=mx,oy=my;float bm=-1;for(int y=-lim;y<=lim;y++)for(int x=-lim;x<=lim;x++)if(x*x+y*y<=lim*lim){float m=med(mx+x,my+y);if(m>bm){bm=m;ox=mx+x;oy=my+y;}}
 double R=0;for(int p:px)R=max(R,hypot(p%N-ox,p/N-oy));
 static float P[66][360];static double src[360],dst[360];vector<float>pk[66];
 for(int k=0;k<66;k++){double r=(.10+.01*k)*R;float l[360];for(int t=0;t<360;t++)l[t]=med(ox+sin(t*M_PI/180)*r,oy-cos(t*M_PI/180)*r);
  float w[51];for(int t=0;t<360;t++){for(int i=-25;i<=25;i++)w[i+25]=l[(t+i+360)%360];nth_element(w,w+25,w+51);P[k][t]=w[25];src[t]=P[k][t];}
  double mn=*min_element(src,src+360),ma=*max_element(src,src+360);if(ma-mn<2)continue;for(int t=0;t<360;t++)src[t]-=mn;
  int n=sp.SearchHighRes(src,dst,360,10,5,false,1,false,3);for(int i=0;i<n;i++)pk[k].push_back(sp.GetPositionX()[i]);sort(pk[k].begin(),pk[k].end());}
 for(int q=0;q<4;q++){vector<vector<pair<double,double>>>G;for(int k=q*10;k<q*10+35&&k<66;k++)for(float a:pk[k]){int b=-1;double bd=15;double v=a;for(size_t g=0;g<G.size();g++){auto&e=G[g].back();if(k-e.first>3||k==e.first)continue;double d=a-e.second;if(wrapLink)d=remainder(d,360.);if(fabs(d)<bd){bd=fabs(d);b=g;v=e.second+d;}}if(b>=0)G[b].push_back({(double)k,v});else G.push_back({{(double)k,a}});}
  vector<pair<int,double>>o;int np=0;for(auto&g:G)if(g.size()>=10){double n=g.size(),x=0,y=0,xx=0,xy=0;for(auto&e:g){x+=e.first;y+=e.second;xx+=e.first*e.first;xy+=e.first*e.second;}o.push_back({(int)n,(n*xy-x*y)/(n*xx-x*x)});}
  sort(o.begin(),o.end(),[](auto&a,auto&b){return a.first>b.first;});if(o.size()>2)o.resize(2);double s=0;for(auto&e:o){np+=e.first;s+=e.first*e.second;}if(np>bn||(np==bn&&np&&fabs(s/np)>fabs(bs))){bn=np;bs=s/np;}}
}
int main(int c,char**v){int N=atoi(v[1]);TSpectrum sp(100);vector<uint8_t>a(N*N),b(N*N);while(fread(a.data(),1,N*N,stdin)==(size_t)N*N){for(int y=0;y<N;y++)for(int x=0;x<N;x++)b[y*N+x]=a[y*N+N-1-x];float o[4];gal(a.data(),N,sp,o[0],o[1],true);gal(b.data(),N,sp,o[2],o[3],true);fwrite(o,4,4,stdout);}}
