// hunt n secs seed [file with start states]  : population annealing. env MODE=both|fwd|one
#include <bits/stdc++.h>
using namespace std;
#include "sim.h"
static uint64_t s0,s1;static inline uint64_t rn(){uint64_t a=s0,b=s1;s0=b;a^=a<<23;s1=a^b^(a>>17)^(b>>26);return s1+b;}static D U(){return(rn()>>11)*0x1.0p-53;}static D G(){return sqrt(-2*log(U()+1e-300))*cos(6.283185307179586*U());}
struct S{D a[4*MX];};int MODE=0;
D score(const S&s,int&c){D n1,n2=1e9;int f=run(s.a,1,&n1,0,1e300);int g=0;if(!MODE)g=run(s.a,-1,&n2,0,1e300);c=f+g;D m=min(n1,n2);return c+(m<1e8?0.9/(1+3*m):0);}
bool sane(const S&s){for(int i=0;i<4*N;i++)if(!(fabs(s.a[i])<30))return false;return true;}
// the same shot turned and moved must give the same number, or it is only rounding noise
bool firm(const S&s,int c){for(int t=0;t<3;t++){D h=.7+1.3*t,co=cos(h),si=sin(h),ox=.137*(t+1),oy=-.211*(t+1);S b;for(int i=0;i<N;i++){const D*p=s.a+4*i;D*q=b.a+4*i;q[0]=co*p[0]-si*p[1]+ox;q[1]=si*p[0]+co*p[1]+oy;q[2]=co*p[2]-si*p[3]+.05*t;q[3]=si*p[2]+co*p[3]-.03*t;}int cc;score(b,cc);if(cc!=c)return false;}return true;}
S norm(S s){D c[4]={0};for(int i=0;i<N;i++)for(int k=0;k<4;k++)c[k]+=s.a[4*i+k]/N;D e=0;for(int i=0;i<N;i++){for(int k=0;k<4;k++)s.a[4*i+k]-=c[k];e+=s.a[4*i+2]*s.a[4*i+2]+s.a[4*i+3]*s.a[4*i+3];}e=sqrt(e/N);for(int i=0;i<N;i++){s.a[4*i+2]/=e;s.a[4*i+3]/=e;}return s;}
S rnd(D R){S s;do{for(int i=0;i<N;i++){s.a[4*i]=G()*R;s.a[4*i+1]=G()*R;s.a[4*i+2]=G();s.a[4*i+3]=G();}}while(!okay(s.a));return s;}
void out(const S&s,int c,const char*tag){printf("%s n=%d c=%d",tag,N,c);for(int i=0;i<4*N;i++)printf(" %.17g",s.a[i]);puts("");fflush(stdout);}
int main(int ac,char**av){N=atoi(av[1]);D secs=atof(av[2]);s0=atoi(av[3])*77777777777ull+5;s1=99194853094755497ull;for(int i=0;i<30;i++)rn();
 auto T0=chrono::steady_clock::now();auto el=[&]{return chrono::duration<D>(chrono::steady_clock::now()-T0).count();};
 vector<S>seeds;if(ac>4){ifstream f(av[4]);string ln;while(getline(f,ln)){size_t p=ln.find("c=");if(p==string::npos)continue;p=ln.find(' ',p);istringstream is(ln.substr(p));vector<D>v;D z;while(is>>z)v.push_back(z);if((int)v.size()==4*N||(int)v.size()==4*N-4){S s;for(size_t i=0;i<v.size();i++)s.a[i]=v[i];if((int)v.size()==4*N-4)s.a[4*N-4]=1e99;seeds.push_back(s);}}}
 long long evals=0;int best=0;S B;const int P=24;vector<pair<D,S>>pop;
 auto anneal=[&](S a,D Ta,int NN){int c;D f=score(a,c);if(!sane(a)||!firm(a,c))f=0;int c0=(int)f;S bb=a;D bf=f;D hi=1,lo=9;if(rn()&1){hi=10-9*U();}for(int it=0;it<NN;it++){S b=a;D st=pow(10,-(rn()%3?lo*U():lo*U()*U()));int w=rn()%5,i=rn()%N;
   if(w==0){b.a[4*i]+=st*G();b.a[4*i+1]+=st*G();}else if(w==1){b.a[4*i+2]+=st*G();b.a[4*i+3]+=st*G();}else if(w==2){for(int k=0;k<4*N;k++)b.a[k]+=st*G();}else if(w==3){for(int k=0;k<4;k++)b.a[4*i+k]+=st*G();}
   else{int j=rn()%N;if(i==j)continue;D dx=b.a[4*i]-b.a[4*j],dy=b.a[4*i+1]-b.a[4*j+1],r=sqrt(dx*dx+dy*dy);if(rn()&1){D g=(r-1)*exp(G()*1.5);D k=(1+g)/r;b.a[4*i]=b.a[4*j]+dx*k;b.a[4*i+1]=b.a[4*j+1]+dy*k;}else{D t=st*G(),cs=cos(t),sn=sin(t);b.a[4*i]=b.a[4*j]+dx*cs-dy*sn;b.a[4*i+1]=b.a[4*j+1]+dx*sn+dy*cs;}}
   if(!okay(b.a)||!sane(b))continue;int cc;D g=score(b,cc);evals++;if(cc>c0&&g>=f&&!firm(b,cc))continue;if(cc>c0)c0=cc;D T=Ta*(1-(D)it/NN)+1e-3;if(g>=f||U()<exp((g-f)/T)){a=b;f=g;if(g>bf){bf=g;bb=b;}}
   if(it%4000==3999&&!MODE){S r=a;int fw=run(r.a,1,0,0,1e300);if(rn()&1){for(int k=0;k<N;k++){r.a[4*k+2]*=-1;r.a[4*k+3]*=-1;}fw=run(r.a,1,0,0,1e300);}if(fw>0){adv(r.a,rn()%fw);r=norm(r);int c2;if(okay(r.a)&&sane(r)){D g2=score(r,c2);if(c2>=(int)f&&firm(r,c2)){a=r;f=g2;}}}}}
  return make_pair(bf,bb);};
 auto addball=[&](S q){D R=0;for(int i=0;i<N-1;i++)R=max(R,hypot(q.a[4*i],q.a[4*i+1]));int m=4*N-4;do{q.a[m]=G()*(1+R);q.a[m+1]=G()*(1+R);q.a[m+2]=G()*pow(10,1-2*U());q.a[m+3]=G()*pow(10,1-2*U());}while(!okay(q.a));int c;D f=score(q,c);for(int t=0;t<4000;t++){S b=q;if(rn()%8==0){b.a[m]=G()*(1+R);b.a[m+1]=G()*(1+R);b.a[m+2]=G();b.a[m+3]=G();}else{D st=pow(10,-6*U());for(int k=0;k<4;k++)b.a[m+k]+=st*G();}if(!okay(b.a))continue;int cc;D g=score(b,cc);if(g>=f){f=g;q=b;}}return q;};
 auto fresh=[&]{if(seeds.empty())return rnd(1+U());S q=seeds[rn()%seeds.size()];if(q.a[4*N-4]>1e98){N--;int fw=run(q.a,1,0,0,1e300);if(rn()&1){for(int k=0;k<N;k++){q.a[4*k+2]*=-1;q.a[4*k+3]*=-1;}fw=run(q.a,1,0,0,1e300);}if(fw&&rn()%3)adv(q.a,rn()%fw);q=norm(q);N++;q=addball(q);}return q;};
 // islands: restart fully every so often, keep elite
 D isl=max(30.0,secs/8);vector<pair<D,S>>elite;D t0=0;
 while(el()<secs){pop.clear();t0=el();while((int)pop.size()<P*3&&el()-t0<isl*0.3)pop.push_back(anneal(fresh(),0.1,15000));
  bool last=el()+isl>secs;if(last)for(auto&e:elite)pop.push_back(e);
  while(el()-t0<isl&&el()<secs){sort(pop.begin(),pop.end(),[](auto&a,auto&b){return a.first>b.first;});if(pop.size()>P)pop.resize(P);
   if((int)pop[0].first>best){best=pop[0].first;B=pop[0].second;fprintf(stderr,"  t=%.0f best=%d\n",el(),best);out(B,best,"rec");}
   if(rn()%14==0)pop.push_back(anneal(fresh(),0.1,40000));else{int k=min(rn()%pop.size(),rn()%pop.size());pop.push_back(anneal(pop[k].second,0.6*U()*U(),50000));}}
  sort(pop.begin(),pop.end(),[](auto&a,auto&b){return a.first>b.first;});fprintf(stderr,"island end t=%.0f top=%.2f\n",el(),pop[0].first);for(int i=0;i<3&&i<(int)pop.size();i++)elite.push_back(pop[i]);}
 fprintf(stderr,"n=%d final %d evals %lld (%.2f us)\n",N,best,evals,el()*1e6/evals);out(B,best,"final");}
