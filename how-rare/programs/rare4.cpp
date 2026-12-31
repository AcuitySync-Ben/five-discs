// Independent check: P(K>=k) for n hard balls in free space. Direct counting + multilevel splitting.
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>
#include <algorithm>
#include <string>
#include <ctime>
using namespace std;
struct Rng{ uint64_t s[4]; bool has=false; double sp;
  static uint64_t sm(uint64_t&x){uint64_t z=(x+=0x9e3779b97f4a7c15ULL);z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;z=(z^(z>>27))*0x94d049bb133111ebULL;return z^(z>>31);}
  Rng(uint64_t seed){for(auto&q:s)q=sm(seed);}
  static uint64_t rl(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
  uint64_t next(){uint64_t r=rl(s[0]+s[3],23)+s[0],t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rl(s[3],45);return r;}
  double u(){return (next()>>11)*0x1.0p-53;}
  int k(int n){return (int)(u()*n);}
  double g(){ if(has){has=false;return sp;} double a,b,r; do{a=2*u()-1;b=2*u()-1;r=a*a+b*b;}while(r>=1||r==0); double f=sqrt(-2*log(r)/r); sp=b*f;has=true;return a*f;}
};
static int KLOG=getenv("KLOG")?atoi(getenv("KLOG")):99;
static int GAPMODE=0; // 0: final free motion only; 1: every free stretch
template<int N,int D,class T> struct St{T x[N][D],v[N][D];};
// advance. If tmax<0: run for ever, return number of collisions, update mingap. Else advance to tmax.
template<int N,int D,class T> int go(St<N,D,T>&s,T tmax,T&gap){
  int K=0; T left=tmax; bool inf=tmax<0;
  for(;;){
    T best=1e300;int bi=-1,bj=-1; T segc[N*N],segg[N*N];int ns=0;
    for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){
      T b=0,a=0,c=-1; for(int d=0;d<D;d++){T dx=s.x[i][d]-s.x[j][d],dv=s.v[i][d]-s.v[j][d];b+=dx*dv;a+=dv*dv;c+=dx*dx;}
      if(b>=0)continue;
      T disc=b*b-a*c;
      if(disc>0){T t=c/(-b+sqrt(disc)); if(t<0)t=0; if(t<best){best=t;bi=i;bj=j;}}
      else if(inf){segc[ns]=-b/a;segg[ns++]=-disc/a;} // dmin^2-1
    }
    if(inf && (GAPMODE==1||bi<0)) for(int q=0;q<ns;q++) if(bi<0||segc[q]<best){T h=sqrt(1+segg[q])-1; if(h<gap)gap=h;}
    if(bi<0||(!inf&&best>=left)){ if(!inf)for(int i=0;i<N;i++)for(int d=0;d<D;d++)s.x[i][d]+=left*s.v[i][d]; return K;}
    for(int i=0;i<N;i++)for(int d=0;d<D;d++)s.x[i][d]+=best*s.v[i][d];
    left-=best;
    T e[D],r2=0,p=0; for(int d=0;d<D;d++){e[d]=s.x[bi][d]-s.x[bj][d];r2+=e[d]*e[d];}
    for(int d=0;d<D;d++)p+=(s.v[bi][d]-s.v[bj][d])*e[d]; p/=r2;
    for(int d=0;d<D;d++){s.v[bi][d]-=p*e[d];s.v[bj][d]+=p*e[d];}
    if(++K>400){fprintf(stderr,"runaway\n");return K;}
  }
}
template<int N,int D,class T> int evalK(const St<N,D,T>&s,T&gap){
  gap=1e300; St<N,D,T>a=s; int K=go<N,D,T>(a,T(-1),gap); a=s; for(auto&r:a.v)for(auto&q:r)q=-q; K+=go<N,D,T>(a,T(-1),gap); return K;}
template<int N,int D> struct Sys{
  typedef St<N,D,double> S; double rc; Rng R;
  Sys(double s,uint64_t seed):R(seed){rc=0.5*pow(N/s,1.0/D)-0.5;}
  bool nov(const S&s){for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){double c=0;for(int d=0;d<D;d++){double q=s.x[i][d]-s.x[j][d];c+=q*q;}if(c<1-1e-12)return false;}return true;}
  bool inb(const S&s){for(int i=0;i<N;i++){double c=0;for(int d=0;d<D;d++)c+=s.x[i][d]*s.x[i][d];if(c>rc*rc)return false;}return true;}
  void draw(S&s){
    do{ for(int i=0;i<N;i++){double c;do{c=0;for(int d=0;d<D;d++){double q=2*R.u()-1;s.x[i][d]=q;c+=q*q;}}while(c>1);for(int d=0;d<D;d++)s.x[i][d]*=rc;} }while(!nov(s));
    for(auto&r:s.v)for(auto&q:r)q=R.g(); }
  double level(const S&s){double g;int K=evalK<N,D,double>(s,g);double f=g>1e200?0:1/(1+g);return K+min(f,1-1e-12);}
  void flow(S&s,double T){double g=0; if(T>=0){go<N,D,double>(s,T,g);}else{for(auto&r:s.v)for(auto&q:r)q=-q;go<N,D,double>(s,-T,g);for(auto&r:s.v)for(auto&q:r)q=-q;}}
  // perturbation reversible w.r.t. Lebesgue(x, no overlap) x normal(v)
  double emax=8; long tr[4][10]={},ac[4][10]={};
  bool perturb(S&s,int what,double e){ // what bit1 v, bit2 x
    int m=R.k(3); int i0=0,i1=N; if(m==1){i0=R.k(N);i1=i0+1;} else if(m==2){i0=R.k(N);i1=i0+1;}
    int only=m==2?R.k(D):-1;
    if(what&1){double c=sqrt(1-e*e);for(int i=i0;i<i1;i++)for(int d=0;d<D;d++)if(only<0||d==only)s.v[i][d]=c*s.v[i][d]+e*R.g();}
    if(what&2){for(int i=i0;i<i1;i++)for(int d=0;d<D;d++)if(only<0||d==only)s.x[i][d]+=e*R.g(); return nov(s);}
    return true;}
  void move(S&s,double&lv,double L){
    double r=R.u(); double le=R.u()<0.75?4*R.u():4+(emax-4)*R.u(); double e=pow(10,-le); int bin=(int)le;
    if(r<0.15){ // exact invariances: common velocity, overall speed, then time shift
      double m[D]={},w=0; for(int d=0;d<D;d++){for(int i=0;i<N;i++)m[d]+=s.v[i][d]/N;}
      for(int i=0;i<N;i++)for(int d=0;d<D;d++){double q=s.v[i][d]-m[d];w+=q*q;}
      double c=0;for(int q=0;q<D*(N-1);q++){double h=R.g();c+=h*h;} double f=sqrt(c/w);
      S t=s; for(int d=0;d<D;d++){double h=R.g()/sqrt((double)N);for(int i=0;i<N;i++)t.v[i][d]=(s.v[i][d]-m[d])*f+h;}
      double tl=level(t); if(tl>=L){s=t;lv=tl;}
      t=s; double T=pow(10,-2+3*R.u());if(R.u()<0.5)T=-T; flow(t,T); tr[0][0]++; if(!inb(t)||!nov(t))return; tl=level(t); if(tl>=L){s=t;lv=tl;ac[0][0]++;}
    } else if(r<0.45){ int w=1+R.k(3); S t=s; tr[1][bin]++; if(!perturb(t,w,e)||!inb(t))return; double tl=level(t); if(tl>=L){s=t;lv=tl;ac[1][bin]++;} }
    else { int w=1+R.k(3); S t=s; double T=pow(10,-1.5+2.5*R.u());if(R.u()<0.5)T=-T; tr[2][bin]++; flow(t,T); if(!perturb(t,w,e))return; flow(t,-T); if(!inb(t)||!nov(t))return; double tl=level(t); if(tl>=L){s=t;lv=tl;ac[2][bin]++;} }
  }
  void direct(double secs){ clock_t c0=clock(); vector<long> h(60,0); long n=0; S s; double g; while(1){ if((n&65535)==0&&double(clock()-c0)/CLOCKS_PER_SEC>secs)break; draw(s); int K=evalK<N,D,double>(s,g); h[min(59,K)]++; n++;
      if(K>=KLOG){St<N,D,long double>t;for(int u=0;u<N;u++)for(int d=0;d<D;d++){t.x[u][d]=s.x[u][d];t.v[u][d]=s.v[u][d];}long double q;GAPMODE=1;evalK<N,D,double>(s,g);int KL=evalK<N,D,long double>(t,q);GAPMODE=0;fprintf(stderr,"event K=%d longdouble K=%d mingap=%.3e\n",K,KL,(double)q);} }
    printf("DIRECT n=%d d=%d samples=%ld",N,D,n); for(int k=0;k<40;k++)if(h[k])printf(" %d:%ld",k,h[k]); puts(""); fflush(stdout);}
  // splitting. if levels empty -> adaptive with p0, thresholds always stop at each integer
  void split(int NP,int M,int kmax,double p0,vector<double>&levels,bool adapt,uint64_t seed){
    clock_t c0=clock(); vector<S>p(NP),q(NP);vector<double>l(NP),ql(NP);vector<int>a(NP),qa(NP);
    for(int i=0;i<NP;i++){draw(p[i]);l[i]=level(p[i]);a[i]=i;}
    double lp=0; double L=-1; size_t it=0; memset(tr,0,sizeof tr);memset(ac,0,sizeof ac);
    printf("SPLIT n=%d d=%d gap=%d NP=%d M=%d seed=%lu %s\n",N,D,GAPMODE,NP,M,(unsigned long)seed,adapt?"pilot":"fixed");
    while(1){
      double nL; if(adapt){vector<double>z=l;size_t m=(size_t)((1-p0)*NP);nth_element(z.begin(),z.begin()+m,z.end());nL=z[m];double ni=floor(L)+1; if(L<0)ni=1; if(nL>=ni)nL=ni; if(nL<=L)nL=nextafter(L,1e9);} else {if(it>=levels.size())break;nL=levels[it];}
      it++; vector<int> sv;for(int i=0;i<NP;i++)if(l[i]>=nL)sv.push_back(i);
      if(sv.empty()){printf("  EXTINCT at level %.6f\n",nL);lp=-1e9;break;}
      L=nL; if(adapt)levels.push_back(L); lp+=log10((double)sv.size()/NP);
      bool integer=(L==floor(L)); 
      if(integer){vector<int>f;for(int i:sv)f.push_back(a[i]);sort(f.begin(),f.end());int nf=unique(f.begin(),f.end())-f.begin();
        int bad=0; for(int i:sv){St<N,D,long double>t;for(int u=0;u<N;u++)for(int d=0;d<D;d++){t.x[u][d]=p[i].x[u][d];t.v[u][d]=p[i].v[u][d];}long double g;int K=evalK<N,D,long double>(t,g);if(K!=(int)floor(l[i]))bad++;}
        printf("  k>=%d log10P=%.4f surv=%zu families=%d Kdiffers_longdouble=%d t=%.0fs\n",(int)L,lp,sv.size(),nf,bad,double(clock()-c0)/CLOCKS_PER_SEC);fflush(stdout);
        if((int)L==kmax)break;}
      for(int i=(int)sv.size()-1;i>0;i--)swap(sv[i],sv[R.k(i+1)]);
      for(int i=0;i<NP;i++){int j=sv[i%sv.size()];q[i]=p[j];ql[i]=l[j];qa[i]=a[j];}
      p.swap(q);l.swap(ql);a.swap(qa);
      int MM=M; if(L<2)MM=max(5,M/4);
      for(int i=0;i<NP;i++)for(int m=0;m<MM;m++)move(p[i],l[i],L);
    }
    if(adapt){printf("  nlevels=%zu; acceptance by decade of step: shift %.3f |",levels.size(),(double)ac[0][0]/max(1L,tr[0][0]));for(int k=1;k<3;k++){for(int b=0;b<(int)emax;b++)printf(" %.2f",(double)ac[k][b]/max(1L,tr[k][b]));printf(" |");}puts("");}
    fflush(stdout);
  }
  void selftest(){ // K unchanged under time shift; energy conserved; max K
    long bad=0,mx=0,n=300000;double de=0;for(long i=0;i<n;i++){S s;draw(s);double g,g2;int K=evalK<N,D,double>(s,g);double e0=0,e1=0;for(auto&r:s.v)for(auto q:r)e0+=q*q;S t=s;flow(t,3*R.g());for(auto&r:t.v)for(auto q:r)e1+=q*q;int K2=evalK<N,D,double>(t,g2);if(K!=K2)bad++;if(K>mx)mx=K;de=max(de,fabs(e1-e0)/e0);}
    printf("SELFTEST n=%d d=%d trials=%ld K_changed_by_shift=%ld maxK=%ld energy_err=%.1e\n",N,D,n,bad,mx,de);}
};
template<int N,int D> void mainT(int c,char**v){
  string m=v[1]; double s=atof(v[4]); uint64_t seed=strtoull(v[5],0,10); Sys<N,D> y(s,seed*7919+N*101+D);
  if(m=="direct")y.direct(atof(v[6]));
  else if(m=="self")y.selftest();
  else { int NP=atoi(v[6]),M=atoi(v[7]),kmax=atoi(v[8]),nrep=atoi(v[9]); double p0=atof(v[10]); GAPMODE=atoi(v[11]);
    vector<double>L; y.split(NP/2,M,kmax,p0,L,true,seed); for(int r=0;r<nrep;r++){Sys<N,D> z(s,(seed*1000003+r)*7919+N*101+D+77);z.split(NP,M,kmax,p0,L,false,seed*100+r);} }
}
int main(int c,char**v){int n=atoi(v[2]),d=atoi(v[3]);
  if(d==2){if(n==3)mainT<3,2>(c,v);if(n==4)mainT<4,2>(c,v);if(n==5)mainT<5,2>(c,v);if(n==6)mainT<6,2>(c,v);if(n==2)mainT<2,2>(c,v);}
  else{if(n==3)mainT<3,3>(c,v);if(n==4)mainT<4,3>(c,v);if(n==5)mainT<5,3>(c,v);if(n==2)mainT<2,3>(c,v);}
}
