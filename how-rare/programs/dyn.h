// n equal balls of diameter 1 in DIM dimensions, no walls. Event-driven count of all collisions, in one time direction.
#ifndef DIM
#define DIM 2
#endif
#define MX 9
#define NC (MX*2*DIM)
typedef double D;
static int N;static int CAP=400;
// state layout: for ball i: a[i*2*DIM .. +DIM-1] position, then velocity
static int ev[402][2];static D evt[402];
// near: how close the final state is to one more collision (small = close). Approaching pairs that miss: the gap. Others: 10..20.
static int run(const D*a,int dir,D*near,int log){
  D x[MX][DIM],v[MX][DIM],tb[MX],pt[MX][MX],pm[MX][MX];int n=N,c=0;D now=0;
  for(int i=0;i<n;i++){tb[i]=0;for(int k=0;k<DIM;k++){x[i][k]=a[i*2*DIM+k];v[i][k]=dir*a[i*2*DIM+DIM+k];}}
  auto pr=[&](int i,int j){D b=0,vv=0,rr=0;for(int k=0;k<DIM;k++){D dx=x[i][k]+v[i][k]*(now-tb[i])-x[j][k]-v[j][k]*(now-tb[j]),dv=v[i][k]-v[j][k];b+=dx*dv;vv+=dv*dv;rr+=dx*dx;}
    D T=1e300,M;if(b<0){D q=b*b-vv*(rr-1);if(q>0){D t=(rr-1)/(-b+__builtin_sqrt(q));if(t<0)t=0;T=now+t;M=0;}else{D m=rr-b*b/vv;M=__builtin_sqrt(m>1?m:1)-1;}}else M=10*(1+b/__builtin_sqrt(vv*rr+1e-300));pt[i][j]=T;pm[i][j]=M;};
  for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)pr(i,j);
  while(c<CAP){D bt=1e299;int p=-1,q=-1;for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)if(pt[i][j]<bt){bt=pt[i][j];p=i;q=j;}
    if(p<0)break;now=bt;D r[DIM],rr=0,s=0;for(int k=0;k<DIM;k++){x[p][k]+=v[p][k]*(now-tb[p]);x[q][k]+=v[q][k]*(now-tb[q]);r[k]=x[p][k]-x[q][k];rr+=r[k]*r[k];}tb[p]=tb[q]=now;
    for(int k=0;k<DIM;k++)s+=(v[p][k]-v[q][k])*r[k];s/=rr;for(int k=0;k<DIM;k++){v[p][k]-=s*r[k];v[q][k]+=s*r[k];}
    if(log){ev[c][0]=p;ev[c][1]=q;evt[c]=now;}c++;
    for(int k=0;k<n;k++){if(k!=p)pr(k<p?k:p,k<p?p:k);if(k!=q&&k!=p)pr(k<q?k:q,k<q?q:k);}
    pt[p][q]=1e300;{D b=0,vv=0,r2=0;for(int k=0;k<DIM;k++){D dv=v[p][k]-v[q][k];b+=r[k]*dv;vv+=dv*dv;r2+=r[k]*r[k];}pm[p][q]=10*(1+b/__builtin_sqrt(vv*r2+1e-300));}}
  if(near){D m=1e9;for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)if(pm[i][j]<m)m=pm[i][j];*near=m;}
  return c;}
static int apart(const D*a){for(int i=0;i<N;i++)for(int j=0;j<i;j++){D rr=0;for(int k=0;k<DIM;k++){D d=a[i*2*DIM+k]-a[j*2*DIM+k];rr+=d*d;}if(rr<1)return 0;}return 1;}
// follow the true motion to time t (t may be negative)
static void flow(D*a,D t){int dir=t<0?-1:1;D T=t<0?-t:t;int c=run(a,dir,0,1);D now=0;int n=N;
  for(int i=0;i<n;i++)for(int k=0;k<DIM;k++)a[i*2*DIM+DIM+k]*=dir;
  for(int e=0;e<c&&evt[e]<T;e++){D d=evt[e]-now;now=evt[e];for(int i=0;i<n;i++)for(int k=0;k<DIM;k++)a[i*2*DIM+k]+=d*a[i*2*DIM+DIM+k];
    D*p=a+ev[e][0]*2*DIM,*q=a+ev[e][1]*2*DIM,rr=0,s=0;for(int k=0;k<DIM;k++){D r=p[k]-q[k];rr+=r*r;s+=r*(p[DIM+k]-q[DIM+k]);}s/=rr;for(int k=0;k<DIM;k++){D r=p[k]-q[k];p[DIM+k]-=s*r;q[DIM+k]+=s*r;}}
  for(int i=0;i<n;i++)for(int k=0;k<DIM;k++){a[i*2*DIM+k]+=(T-now)*a[i*2*DIM+DIM+k];a[i*2*DIM+DIM+k]*=dir;}}
