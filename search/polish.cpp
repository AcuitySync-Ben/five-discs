// polish file minc seconds_per_shot : move a shot to the middle of the region of starts with the same number of bumps, then print it with few decimals
#include <bits/stdc++.h>
using namespace std;
#include "sim.h"
static mt19937_64 R(7);static normal_distribution<D> Z(0,1);
struct S{D a[4*MX];};
int cnt(const S&s){return run(s.a,1,0,0,1e300)+run(s.a,-1,0,0,1e300);}
S norm(S s){D c[4]={0};for(int i=0;i<N;i++)for(int k=0;k<4;k++)c[k]+=s.a[4*i+k]/N;D e=0,r=0;for(int i=0;i<N;i++){for(int k=0;k<4;k++)s.a[4*i+k]-=c[k];e+=s.a[4*i+2]*s.a[4*i+2]+s.a[4*i+3]*s.a[4*i+3];}e=sqrt(e/N);for(int i=0;i<N;i++){s.a[4*i+2]/=e;s.a[4*i+3]/=e;}return s;}
// one round: mean of survivors
D step(S&m,D sg,int c,int K,bool move){int n=4*N;vector<D>w(n,0);int ok=0;for(int t=0;t<K;t++){S b=m;D g[4*MX];for(int k=0;k<n;k++){g[k]=Z(R);b.a[k]+=sg*g[k];}if(!okay(b.a)||cnt(b)<c)continue;ok++;for(int k=0;k<n;k++)w[k]+=g[k];}
  if(move&&ok>0){S b=m;for(D f=1.0;f>.1;f*=.5){b=m;for(int k=0;k<n;k++)b.a[k]+=f*sg*w[k]/ok*1.0;if(okay(b.a)&&cnt(b)>=c){m=norm(b);break;}}}return (D)ok/K;}
int main(int ac,char**av){ifstream f(av[1]);int minc=atoi(av[2]);D secs=atof(av[3]);string ln;vector<pair<int,S>>in;while(getline(f,ln)){size_t p=ln.find("c="),q=ln.find("n=");if(p==string::npos)continue;int c=atoi(ln.c_str()+p+2);if(c<minc)continue;N=atoi(ln.c_str()+q+2);p=ln.find(' ',p);istringstream is(ln.substr(p));S s;for(int k=0;k<4*N;k++)is>>s.a[k];in.push_back({c,s});}
 for(auto&pr:in){int c=pr.first;D bs=0;S bm;auto T0=chrono::steady_clock::now();auto el=[&]{return chrono::duration<D>(chrono::steady_clock::now()-T0).count();};
  // all starting moments
  vector<S>st;{S r=pr.second;int fw=run(r.a,1,0,1,1e300);for(int d=0;d<2;d++){S q=pr.second;if(d)for(int k=0;k<N;k++){q.a[4*k+2]*=-1;q.a[4*k+3]*=-1;}int w=run(q.a,1,0,0,1e300);for(int k=-1;k<w-1;k++){S z=q;if(k>=0)adv(z.a,k);z=norm(z);if(okay(z.a)&&cnt(z)==c)st.push_back(z);}}(void)fw;}
  vector<pair<D,S>>v;for(auto&z:st){D sg=1e-9;S m=z;for(int it=0;it<60;it++){D p=step(m,sg,c,300,true);if(p>.35)sg*=1.7;else if(p<.12)sg/=1.7;}v.push_back({sg,m});}
  sort(v.begin(),v.end(),[](auto&a,auto&b){return a.first>b.first;});if(v.size()>4)v.resize(4);
  while(el()<secs)for(auto&z:v){for(int it=0;it<10;it++){D p=step(z.second,z.first,c,3000,true);if(p>.3)z.first*=1.12;else if(p<.15)z.first/=1.12;}}
  sort(v.begin(),v.end(),[](auto&a,auto&b){return a.first>b.first;});bs=v[0].first;bm=v[0].second;
  printf("mid n=%d c=%d",N,c);for(int k=0;k<4*N;k++)printf(" %.17g",bm.a[k]);printf("\n");fprintf(stderr,"c=%d sigma %.3g (others %.3g)\n",c,bs,v.size()>1?v[1].first:0.0);
  for(int d=1;d<=9;d++){D q=pow(10,d);bool got=false;for(auto&z:v){for(int t=0;t<400000&&!got;t++){S b=z.second;D sc=exp(.6*Z(R)*(t>0)),vs=exp(1.0*Z(R)*(t>0)),an=6.283*(t>0)*(R()%100000)/1e5,C=cos(an),Sn=sin(an);(void)sc;for(int i=0;i<N;i++){D*p=b.a+4*i;D x=p[0],y=p[1],u=p[2]*vs,w=p[3]*vs;p[0]=C*x-Sn*y;p[1]=Sn*x+C*y;p[2]=C*u-Sn*w;p[3]=Sn*u+C*w;}if(vs>3||vs<.3)continue;for(int k=0;k<4*N;k++)b.a[k]=round(b.a[k]*q)/q;if(okay(b.a)&&cnt(b)==c){printf("dec%d n=%d c=%d",d,N,c);for(int k=0;k<4*N;k++)printf(" %.*f",d,b.a[k]);printf("\n");fflush(stdout);got=true;}}if(got)break;}if(got)break;}}}
