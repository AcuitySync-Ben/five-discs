// n equal discs of width 1 on frictionless ice. Counts every bump, forwards and backwards in time.
#define MX 12
typedef double D;
static int N;
static inline D sq_(D a){return __builtin_sqrt(a);}
static int ev[400][2];static D evt[400];static int nev; // log of the last logged run
static int CAP=300;
// a = x0 y0 u0 v0 x1 ... ; dir=+1 or -1. near = smallest gap by which a later pair missed (forward end state only)
static int run(const D*a,int dir,D*near,int log,D horizon){
  D x[MX],y[MX],u[MX],v[MX],tb[MX],pt[MX][MX],pm[MX][MX];int n=N,c=0;D now=0;
  for(int i=0;i<n;i++){x[i]=a[4*i];y[i]=a[4*i+1];u[i]=dir*a[4*i+2];v[i]=dir*a[4*i+3];tb[i]=0;}
#define PAIR(i,j) {D xi=x[i]+u[i]*(now-tb[i]),yi=y[i]+v[i]*(now-tb[i]),xj=x[j]+u[j]*(now-tb[j]),yj=y[j]+v[j]*(now-tb[j]);D dx=xi-xj,dy=yi-yj,du=u[i]-u[j],dv=v[i]-v[j],b=dx*du+dy*dv;D T=1e300,M=1e9;if(b<0){D vv=du*du+dv*dv,cc=dx*dx+dy*dy-1,q=b*b-vv*cc;if(q>0){D t=cc/(-b+sq_(q));if(t<0)t=0;T=now+t;}else{D m=dx*dx+dy*dy-b*b/vv;M=sq_(m>1?m:1)-1;}}pt[i][j]=T;pm[i][j]=M;}
  for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)PAIR(i,j)
  while(c<CAP){D bt=1e299;int bi=-1,bj=-1;for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)if(pt[i][j]<bt){bt=pt[i][j];bi=i;bj=j;}
    if(bi<0||bt>horizon)break;now=bt;
    x[bi]+=u[bi]*(now-tb[bi]);y[bi]+=v[bi]*(now-tb[bi]);x[bj]+=u[bj]*(now-tb[bj]);y[bj]+=v[bj]*(now-tb[bj]);tb[bi]=tb[bj]=now;
    D dx=x[bi]-x[bj],dy=y[bi]-y[bj],r=1/sq_(dx*dx+dy*dy);dx*=r;dy*=r;D p=(u[bi]-u[bj])*dx+(v[bi]-v[bj])*dy;u[bi]-=p*dx;v[bi]-=p*dy;u[bj]+=p*dx;v[bj]+=p*dy;
    if(log){ev[c][0]=bi;ev[c][1]=bj;evt[c]=now;}c++;
    for(int k=0;k<n;k++){if(k!=bi){int i=k<bi?k:bi,j=k<bi?bi:k;PAIR(i,j)}if(k!=bj&&k!=bi){int i=k<bj?k:bj,j=k<bj?bj:k;PAIR(i,j)}}
    pt[bi][bj]=1e300;pm[bi][bj]=1e9;}
  if(near){D m=1e9;for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)if(pm[i][j]<m)m=pm[i][j];*near=c>=CAP?1e9:m;}
  if(log)nev=c;return c;}
static int okay(const D*a){for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){D dx=a[4*i]-a[4*j],dy=a[4*i+1]-a[4*j+1];if(dx*dx+dy*dy<1)return 0;}return 1;}
// state just after event k (halfway to event k+1) when running forwards
static void adv(D*a,int k){D nr;int c=run(a,1,0,1,1e300);if(!c)return;if(k>=c)k=c-1;D t0=k<0?0:evt[k],t1=k+1<c?evt[k+1]:t0+.5;if(k<0)t1=evt[0];D T=(t0+t1)/2;
  int n=N;D now=0;for(int e=0;e<=k;e++){D d=evt[e]-now;for(int i=0;i<n;i++){a[4*i]+=a[4*i+2]*d;a[4*i+1]+=a[4*i+3]*d;}now=evt[e];D*p=a+4*ev[e][0],*q=a+4*ev[e][1];D dx=p[0]-q[0],dy=p[1]-q[1],r=1/sq_(dx*dx+dy*dy);dx*=r;dy*=r;D s=(p[2]-q[2])*dx+(p[3]-q[3])*dy;p[2]-=s*dx;p[3]-=s*dy;q[2]+=s*dx;q[3]+=s*dy;}
  D d=T-now;for(int i=0;i<n;i++){a[4*i]+=a[4*i+2]*d;a[4*i+1]+=a[4*i+3]*d;}}
