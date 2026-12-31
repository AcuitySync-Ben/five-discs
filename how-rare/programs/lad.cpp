// third method: one long walk up and down a ladder of levels (expanded ensemble). own dynamics, own moves.
// law: centres uniform in ball radius Rc without overlap, velocities normal. state (x,j) with x in {level>=L_j}, weight 1/Z_j.
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <random>
#include <algorithm>
#include <chrono>
#include <cstring>
using namespace std;
#ifndef DM
#define DM 2
#endif
typedef double D; static int N; static D Rc;
static mt19937_64 g; static uniform_real_distribution<D> UU(0,1); static normal_distribution<D> GG; static D U(){return UU(g);} static D G(){return GG(g);}
struct S{D x[9][DM],v[9][DM];};
// simple dynamics: move all balls to every event
static int go(S&s,D T,bool inf,D&gap){int K=0;gap=1e9;for(;;){D best=inf?1e300:T;int p=-1,q=-1;D gm=1e9;
  for(int i=1;i<N;i++)for(int j=0;j<i;j++){D b=0,a=0,c=0;for(int d=0;d<DM;d++){D u=s.x[i][d]-s.x[j][d],w=s.v[i][d]-s.v[j][d];b+=u*w;a+=w*w;c+=u*u;}
    if(b>=0)continue;D disc=b*b-a*(c-1);if(disc<=0){D m=c-b*b/a;D h=sqrt(max(m,1.0))-1;if(h<gm)gm=h;continue;}
    D t=(c-1)/(sqrt(disc)-b);if(t<0)t=0;if(t<best){best=t;p=i;q=j;}}
  if(p<0){if(!inf)for(int i=0;i<N;i++)for(int d=0;d<DM;d++)s.x[i][d]+=T*s.v[i][d];gap=gm;return K;}
  for(int i=0;i<N;i++)for(int d=0;d<DM;d++)s.x[i][d]+=best*s.v[i][d];if(!inf)T-=best;
  D e[DM],r=0,w=0;for(int d=0;d<DM;d++){e[d]=s.x[p][d]-s.x[q][d];r+=e[d]*e[d];w+=e[d]*(s.v[p][d]-s.v[q][d]);}w/=r;for(int d=0;d<DM;d++){s.v[p][d]-=w*e[d];s.v[q][d]+=w*e[d];}
  if(++K>300)return K;}}
static void rev(S&s){for(int i=0;i<N;i++)for(int d=0;d<DM;d++)s.v[i][d]=-s.v[i][d];}
static D level(const S&s,int&K){S a=s;D g1,g2;K=go(a,0,true,g1);a=s;rev(a);K+=go(a,0,true,g2);D h=min(g1,g2);D f=h>1e8?0:1/(1+h);return K+min(f,1-1e-12);}
static void flow(S&s,D t){D z;if(t>=0)go(s,t,false,z);else{rev(s);go(s,-t,false,z);rev(s);}}
static bool okp(const S&s){for(int i=0;i<N;i++){D c=0;for(int d=0;d<DM;d++)c+=s.x[i][d]*s.x[i][d];if(c>Rc*Rc)return false;for(int j=0;j<i;j++){D r=0;for(int d=0;d<DM;d++){D u=s.x[i][d]-s.x[j][d];r+=u*u;}if(r<1)return false;}}return true;}
static bool nov(const S&s){for(int i=0;i<N;i++)for(int j=0;j<i;j++){D r=0;for(int d=0;d<DM;d++){D u=s.x[i][d]-s.x[j][d];r+=u*u;}if(r<1)return false;}return true;}
static void draw(S&s){do{for(int i=0;i<N;i++)for(int d=0;d<DM;d++)s.x[i][d]=Rc*(2*U()-1);}while(!okp(s));for(int i=0;i<N;i++)for(int d=0;d<DM;d++)s.v[i][d]=G();}
static D emax=7;
// one move that keeps law restricted to level>=L
static int ac[2][12],tr[2][12];
static void move(S&s,D&lv,int&K,D L){D r=U();
  if(r<0.1){D t=pow(10,-1.5+2.5*U())*(U()<.5?-1:1);S z=s;flow(z,t);if(!okp(z))return;int k;D l=level(z,k);if(l>=L){s=z;lv=l;K=k;}return;}
  if(r<0.13){S z=s;D m[DM]={};for(int d=0;d<DM;d++){for(int i=0;i<N;i++)m[d]+=s.v[i][d]/N;D h=G()/sqrt((D)N);for(int i=0;i<N;i++)z.v[i][d]+=h-m[d];}
     D w=0;for(int d=0;d<DM;d++){D q=0;for(int i=0;i<N;i++)q+=z.v[i][d];q/=N;for(int i=0;i<N;i++){D y=z.v[i][d]-q;w+=y*y;}}D c=0;for(int q=0;q<DM*(N-1);q++){D h=G();c+=h*h;}D f=sqrt(c/w);
     for(int d=0;d<DM;d++){D q=0;for(int i=0;i<N;i++)q+=z.v[i][d];q/=N;for(int i=0;i<N;i++)z.v[i][d]=q+(z.v[i][d]-q)*f;}
     int k;D l=level(z,k);if(l>=L){s=z;lv=l;K=k;}return;}
  // flow by random t, small shake, flow back
  int fl=U()<0.7;D t=pow(10,-1.5+2.5*U())*(U()<.5?-1:1);D le=0.2+(emax-0.2)*pow(U(),1.3);D e=pow(10,-le);int b=(int)le;tr[fl][b]++;S z=s;if(fl)flow(z,t);
  int m=g()%3,i0=0,i1=N;if(m){i0=g()%N;i1=i0+1;}int w=1+g()%3;D cc=sqrt(1-e*e);
  if(w&1)for(int i=i0;i<i1;i++)for(int d=0;d<DM;d++)z.v[i][d]=cc*z.v[i][d]+e*G();
  if(w&2)for(int i=i0;i<i1;i++)for(int d=0;d<DM;d++)z.x[i][d]+=e*G();
  if(!nov(z))return;if(fl)flow(z,-t);if(!okp(z))return;int k;D l=level(z,k);if(l>=L){s=z;lv=l;K=k;ac[fl][b]++;}}

#include <string>
#include <sstream>
#include <fstream>
// lad n share k0 k1 secs seed levelfile statefile block sampfiles... : many walkers on a ladder k0..k1, started from saved states at level k0
int main(int c,char**v){N=atoi(v[1]);D share=atof(v[2]);int k0=atoi(v[3]),k1=atoi(v[4]);D secs=atof(v[5]);g.seed(atoi(v[6]));Rc=0.5*pow(N/share,1.0/DM)-0.5;
 vector<D>L,W;{ifstream in(v[7]);D a,b,b0=0;while(in>>a>>b){if(a==k0)b0=b;if(a>=k0&&a<=k1){L.push_back(a);W.push_back(b-b0);}}}int J=L.size();
 struct Wk{S s;D lv;int K,j,top,trip;};vector<Wk>w;string sf=v[8];
 {ifstream in(sf);if(in){string l;while(getline(in,l)){istringstream z(l);Wk q;z>>q.j>>q.top>>q.trip;for(int i=0;i<N;i++){for(int d=0;d<DM;d++)z>>q.s.x[i][d];for(int d=0;d<DM;d++)z>>q.s.v[i][d];}q.lv=level(q.s,q.K);w.push_back(q);}}
  else for(int f=9;f<c;f++){ifstream in(v[f]);string l;int ln=0;while(getline(in,l)){int b=ln/60+1;ln++;if(b!=k0)continue;istringstream z(l);int k;z>>k;Wk q;for(int i=0;i<N;i++){for(int d=0;d<DM;d++)z>>q.s.x[i][d];for(int d=0;d<DM;d++)z>>q.s.v[i][d];}q.lv=level(q.s,q.K);q.j=q.top=q.trip=0;if(q.lv>=k0)w.push_back(q);}}}
 vector<D>nv(J,0),up(J,0);auto t0=chrono::steady_clock::now();auto el=[&]{return chrono::duration<D>(chrono::steady_clock::now()-t0).count();};
 while(el()<secs)for(auto&q:w)for(int r=0;r<40;r++){for(int m=0;m<4;m++)move(q.s,q.lv,q.K,L[q.j]);nv[q.j]++;if(q.j+1<J&&q.lv>=L[q.j+1])up[q.j]++;
   for(int h=0;h<2;h++){int k=q.j+(U()<.5?-1:1);if(k<0||k>=J||q.lv<L[k])continue;if(log10(U())<W[q.j]-W[k])q.j=k;}
   if(q.j==J-1)q.top=1;if(q.j==0&&q.top){q.top=0;q.trip++;}}
 ofstream o(sf);o.precision(17);int tr=0,at=0;for(auto&q:w){tr+=q.trip;at+=q.trip>0;o<<q.j<<' '<<q.top<<' '<<q.trip;for(int i=0;i<N;i++){for(int d=0;d<DM;d++)o<<' '<<q.s.x[i][d];for(int d=0;d<DM;d++)o<<' '<<q.s.v[i][d];}o<<'\n';}
 ofstream cf(sf+".cnt",ios::app);for(int j=0;j<J;j++)cf<<L[j]<<' '<<(long)nv[j]<<' '<<(long)up[j]<<' ';cf<<'\n';
 printf("walkers %zu trips so far %d by %d walkers | visits",w.size(),tr,at);for(int j=0;j<J;j++)printf(" %.0f",nv[j]/1000);printf("\n");D l=0;for(int j=0;j+1<J;j++){l+=log10(up[j]/nv[j]);if(L[j+1]==floor(L[j+1]))printf(" %g:%.2f",L[j+1],l);}printf("\n");}
