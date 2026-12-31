// Odds that n balls thrown together at random ever have at least k collisions (all time), down to very small odds.
// Method: sequential Monte Carlo ("subset simulation"): raise a level step by step, keep the starts above it, and move them around inside.
// args: n share particles moves seed maxseconds
// throw: centres uniform in a ball of radius R-1/2 without overlap, R chosen so that the balls fill `share` of the big ball; velocities normal.
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <random>
#include <vector>
#include <algorithm>
#include <chrono>
#include <cstring>
#include "dyn.h"
using namespace std;
static mt19937_64 g;static uniform_real_distribution<D>U_(0,1);static normal_distribution<D>G_;static D U(){return U_(g);}static D G(){return G_(g);}
struct P{D a[NC];D s;int k;int root;int h[24];};// h = label of the ancestor 1,2,..,24 stages ago
static D Rc;
static int inside(const D*a){for(int i=0;i<N;i++){D r=0;for(int k=0;k<DIM;k++)r+=a[i*2*DIM+k]*a[i*2*DIM+k];if(r>Rc*Rc)return 0;}return 1;}
static void score(P&p){D f,b;int c=run(p.a,1,&f,0)+run(p.a,-1,&b,0);p.k=c;p.s=c+1/(1+min(f,b));}
static D ener(const D*a){D e=0;for(int i=0;i<N;i++)for(int k=0;k<DIM;k++)e+=a[i*2*DIM+DIM+k]*a[i*2*DIM+DIM+k];return e/2;}
int main(int c,char**v){N=atoi(v[1]);D share=atof(v[2]);int M=atoi(v[3]),mv=atoi(v[4]);g.seed(atoi(v[5]));D maxs=atof(v[6]);auto t0=chrono::steady_clock::now();auto el=[&]{return chrono::duration<D>(chrono::steady_clock::now()-t0).count();};
 D R=0.5*pow(N/share,1.0/DIM);Rc=R-0.5;int nc=N*2*DIM;vector<P>a(M),b;
 for(int m=0;m<M;m++){P&p=a[m];do{int ok=1;for(int i=0;i<N&&ok;i++){D r;do{r=0;for(int k=0;k<DIM;k++){D z=Rc*(2*U()-1);p.a[i*2*DIM+k]=z;r+=z*z;}}while(r>Rc*Rc);for(int j=0;j<i;j++){r=0;for(int k=0;k<DIM;k++){D d=p.a[i*2*DIM+k]-p.a[j*2*DIM+k];r+=d*d;}if(r<1){ok=0;break;}}}if(ok)break;}while(1);
  for(int i=0;i<N;i++)for(int k=0;k<DIM;k++)p.a[i*2*DIM+DIM+k]=G();score(p);p.root=m;for(int j=0;j<24;j++)p.h[j]=m;}
 D pde=c>7?atof(v[7]):0.3;int near_=c>8?atoi(v[8]):4,far_=c>9?atoi(v[9]):12;
 D L=-1,lp=0;int stage=0;D lw[4]={0,0,0,0};D ptile=0.4;
 // P(>=k) for k that are already common
 int kdone=0,last=0;FILE*smp=c>10?fopen(v[10],"w"):0;
 while(el()<maxs){
  vector<D>s(M);for(int m=0;m<M;m++)s[m]=a[m].s;vector<D>q=s;nth_element(q.begin(),q.begin()+(int)((1-ptile)*M),q.end());D L2=q[(int)((1-ptile)*M)];
  // stop at every whole number on the way, so that P(>=k) is estimated there
  D ni=floor(L<0?0:L)+1;if(L2>=ni)L2=ni;if(L2<=L){D mn=1e9;for(D z:s)if(z>L&&z<mn)mn=z;L2=mn;if(mn>1e8)break;}
  vector<int>keep;for(int m=0;m<M;m++)if(a[m].s>=L2)keep.push_back(m);if(keep.size()<2)break;
  lp+=log10((D)keep.size()/M);L=L2;stage++;
  if(L==floor(L)){vector<int>r;for(int m:keep)r.push_back(a[m].root);sort(r.begin(),r.end());int roots=unique(r.begin(),r.end())-r.begin();kdone=(int)L;printf("n=%d d=%d share=%g k=%d log10P=%.4f stage=%d roots=%d kept=%d t=%.0f\n",N,DIM,share,kdone,lp,stage,roots,(int)keep.size(),el());fflush(stdout);last=stage;if(smp){for(int j=0;j<60;j++){P&p=a[keep[g()%keep.size()]];fprintf(smp,"%d",p.k);for(int k=0;k<nc;k++)fprintf(smp," %.17g",p.a[k]);fprintf(smp,"\n");}fflush(smp);}}
  if(stage-last>45)break; // no new count for 45 stages (18 powers of ten)
  b.clear();shuffle(keep.begin(),keep.end(),g);for(int m=0;m<M;m++)b.push_back(a[keep[m%keep.size()]]);a.swap(b);
  // relatives: starts that share an ancestor far_ stages ago but none near_ stages ago. Their differences give useful directions.
  for(int m=0;m<M;m++){for(int j=23;j>0;j--)a[m].h[j]=a[m].h[j-1];a[m].h[0]=m;}
  // h[j] = index of the ancestor right after the copying of j stages ago
  vector<vector<int>>fam(M);for(int m=0;m<M;m++)fam[a[m].h[far_]].push_back(m);
  // moves. Each keeps the law "random throw, given level >= L" exactly:
  //  - slice move along a line: a window of random size and place is shrunk around the present start until a point inside the law is found
  //    (line = one ball's place, one ball's velocity, everything, or the difference of two relatives)
  //  - shift of time along the true motion; new overall speed
  D sw[4]={0},sn[4]={0};long long evs=0;
  for(int rep=0;rep<mv;rep++)for(int m=0;m<M;m++){P&p=a[m];D u=U();
   if(u<0.93){int t;D e[NC];memset(e,0,sizeof e);
     if(u<pde){t=3;auto&f=fam[p.h[far_]];if(f.size()<4)continue;int x=f[g()%f.size()],y=f[g()%f.size()];if(a[x].h[near_]==p.h[near_]||a[y].h[near_]==p.h[near_]||x==y)continue;for(int k=0;k<nc;k++)e[k]=a[x].a[k]-a[y].a[k];}
     else{t=g()%3;int i=g()%N;if(t==0)for(int k=0;k<DIM;k++)e[i*2*DIM+k]=G();else if(t==1)for(int k=0;k<DIM;k++)e[i*2*DIM+DIM+k]=G();else for(int k=0;k<nc;k++)e[k]=G();}
     D w=t==3?pow(10,1.2-1.6*U()):pow(10,min(1.0,lw[t]+3.5+1.0*G())),lo=-w*U(),hi=lo+w,E0=ener(p.a)-log(1-U());
     for(int it=0;it<70;it++){D x=lo+(hi-lo)*U();P z=p;for(int k=0;k<nc;k++)z.a[k]+=x*e[k];bool ok=inside(z.a)&&apart(z.a)&&ener(z.a)<=E0;if(ok){evs++;score(z);ok=z.s>=L;}if(ok){p=z;sw[t]+=log10(fabs(x)+1e-300);sn[t]++;break;}if(x<0)lo=x;else hi=x;if(hi-lo<1e-15)break;}}
   else if(u<0.985){D t=pow(10,1-6*U())*(U()<.5?-1:1);P z=p;flow(z.a,t);if(!inside(z.a)||!apart(z.a))continue;score(z);if(z.s>=L)p=z;}
   else{P z=p;D e=0;for(int k=0;k<nc;k++)if(k/DIM%2)e+=z.a[k]*z.a[k];D n2=0;for(int k=0;k<N*DIM;k++){D q=G();n2+=q*q;}D f=sqrt(n2/e);for(int k=0;k<nc;k++)if(k/DIM%2)z.a[k]*=f;score(z);if(z.s>=L)p=z;}}
  for(int t=0;t<3;t++)if(sn[t]>0)lw[t]=sw[t]/sn[t]; // typical size of the last moves sets the next windows
  if(stage%25==0)fprintf(stderr,"stage %d L=%.6f log10P=%.2f steps %.1f %.1f %.1f %.1f evals per move %.1f t=%.0f\n",stage,L,lp,lw[0],lw[1],lw[2],sn[3]?sw[3]/sn[3]:0,evs/(D)M/mv,el());
 }
 int bk=0;for(auto&p:a)bk=max(bk,p.k);for(auto&p:a)if(p.k==bk){printf("best n=%d d=%d k=%d |",N,DIM,bk);for(int k=0;k<nc;k++)printf(" %.17g",p.a[k]);printf("\n");break;}
 printf("end n=%d d=%d share=%g L=%.6f log10P=%.3f t=%.0f\n",N,DIM,share,L,lp,el());}
