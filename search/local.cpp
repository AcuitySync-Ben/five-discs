// local n file minc secs seed : keep a pool of shots with the same number of bumps, wander inside and between them (drift plus near-miss reward) looking for one more
#include <bits/stdc++.h>
using namespace std;
#define main hunt_main
#include "hunt.cpp"
#undef main
int main(int ac,char**av){N=atoi(av[1]);int minc=atoi(av[3]);D secs=atof(av[4]);s0=atoi(av[5])*77777777777ull+5;s1=99194853094755497ull;for(int i=0;i<30;i++)rn();
 vector<pair<D,S>>pool;{ifstream f(av[2]);string ln;while(getline(f,ln)){size_t p=ln.find("c="),q=ln.find("n=");if(p==string::npos||atoi(ln.c_str()+q+2)!=N||atoi(ln.c_str()+p+2)<minc)continue;p=ln.find(' ',p);istringstream is(ln.substr(p));S s;for(int k=0;k<4*N;k++)is>>s.a[k];int c;D f1=score(s,c);if(c>=minc&&firm(s,c))pool.push_back({f1,s});}}
 fprintf(stderr,"pool %zu\n",pool.size());auto T0=chrono::steady_clock::now();auto el=[&]{return chrono::duration<D>(chrono::steady_clock::now()-T0).count();};int best=0;for(auto&p:pool)best=max(best,(int)p.first);long long ev=0;map<int,long>seen;
 size_t P0=pool.size();while(el()<secs){size_t k=rn()%pool.size();S a=pool[k].second;D f=pool[k].first;S bb=a;D bf=f;D Ta=.02+.7*U()*U();const int NN=60000;D lo=3+8*U();int block=rn()%N;
  for(int it=0;it<NN;it++){S b=a;D st=pow(10,-(1+(lo)*U()));int w=rn()%7,i=rn()%N;
   if(w==0){b.a[4*i]+=st*G();b.a[4*i+1]+=st*G();}else if(w==1){b.a[4*i+2]+=st*G();b.a[4*i+3]+=st*G();}else if(w==2){for(int q=0;q<4*N;q++)b.a[q]+=st*G();}else if(w==3){for(int q=0;q<4;q++)b.a[4*i+q]+=st*G();}else if(w==4){for(int q=0;q<4;q++)b.a[4*block+q]+=st*G();}
   else if(w==5){int j=rn()%N;if(i==j)continue;D g[4];for(int q=0;q<4;q++)g[q]=st*G();for(int q=0;q<4;q++){b.a[4*i+q]+=g[q];b.a[4*j+q]+=g[q];}}
   else{int j=rn()%N;if(i==j)continue;D dx=b.a[4*i]-b.a[4*j],dy=b.a[4*i+1]-b.a[4*j+1],r=sqrt(dx*dx+dy*dy);if(rn()&1){D g=(r-1)*exp(G()*1.5);D kk=(1+g)/r;b.a[4*i]=b.a[4*j]+dx*kk;b.a[4*i+1]=b.a[4*j+1]+dy*kk;}else{D t=st*G(),cs=cos(t),sn=sin(t);b.a[4*i]=b.a[4*j]+dx*cs-dy*sn;b.a[4*i+1]=b.a[4*j+1]+dx*sn+dy*cs;}}
   if(!okay(b.a)||!sane(b))continue;int cc;D g=score(b,cc);ev++;if((int)g>(int)f&&!firm(b,cc))continue;D T=Ta*(1-(D)it/NN)+1e-3;if(g>=f||U()<exp((g-f)/T)){a=b;f=g;if(g>bf){bf=g;bb=b;}}
   if(it%3000==2999){S r=a;int fw=run(r.a,1,0,0,1e300);if(rn()&1){for(int q=0;q<N;q++){r.a[4*q+2]*=-1;r.a[4*q+3]*=-1;}fw=run(r.a,1,0,0,1e300);}if(fw>0){adv(r.a,rn()%fw);r=norm(r);int c2;if(okay(r.a)&&sane(r)){D g2=score(r,c2);if(c2>=(int)f&&firm(r,c2)){a=r;f=g2;}}}}}
  int c=(int)bf;if(c>best){best=c;fprintf(stderr,"  t=%.0f best=%d\n",el(),best);}
  if(c>=minc){seen[c]++;if(c>=best)out(bb,c,"loc");
   // keep: better than parent replaces parent, else sometimes add
   if(bf>pool[k].first)pool[k]={bf,bb};else if((int)bf>=minc&&rn()%4==0){if(pool.size()<P0+60)pool.push_back({bf,bb});else{size_t j=rn()%pool.size();if(pool[j].first<=bf||rn()%10==0)pool[j]={bf,bb};}}}}
 fprintf(stderr,"done best %d evals %lld ;",best,ev);for(auto&z:seen)fprintf(stderr," %d:%ld",z.first,z.second);fprintf(stderr,"\n");}
