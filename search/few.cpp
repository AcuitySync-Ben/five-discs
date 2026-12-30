// few file c digits secs seed : random turns of a mid-region shot, positions rounded first, then velocities
#include <bits/stdc++.h>
using namespace std;
#include "sim.h"
struct S{D a[4*MX];};int cnt(const S&s){return run(s.a,1,0,0,1e300)+run(s.a,-1,0,0,1e300);}
int main(int ac,char**av){int c=atoi(av[2]),d=atoi(av[3]);D secs=atof(av[4]);mt19937_64 R(atoi(av[5]));uniform_real_distribution<D>U(0,1);normal_distribution<D>Z(0,1);vector<S>in;ifstream f(av[1]);string ln;while(getline(f,ln)){size_t p=ln.find("c="),q=ln.find("n=");if(p==string::npos||atoi(ln.c_str()+p+2)!=c)continue;N=atoi(ln.c_str()+q+2);p=ln.find(' ',p);istringstream is(ln.substr(p));S s;for(int k=0;k<4*N;k++)is>>s.a[k];in.push_back(s);}
 D q=pow(10,d);auto T0=chrono::steady_clock::now();auto el=[&]{return chrono::duration<D>(chrono::steady_clock::now()-T0).count();};long long n1=0,n2=0;int got=0;
 while(el()<secs){S b=in[R()%in.size()];D an=6.283185307*U(R),C=cos(an),Sn=sin(an),ox=U(R),oy=U(R);for(int i=0;i<N;i++){D*p=b.a+4*i;D x=p[0],y=p[1],u=p[2],w=p[3];p[0]=round((C*x-Sn*y+ox)*q)/q;p[1]=round((Sn*x+C*y+oy)*q)/q;p[2]=C*u-Sn*w;p[3]=Sn*u+C*w;}n1++;if(!okay(b.a)||cnt(b)!=c)continue;n2++;
  for(int t=0;t<3000;t++){S e=b;D vs=exp(log(.1)+U(R)*log(100.0));D gx=.3*Z(R),gy=.3*Z(R);for(int i=0;i<N;i++){e.a[4*i+2]=round((e.a[4*i+2]*vs+gx)*q)/q;e.a[4*i+3]=round((e.a[4*i+3]*vs+gy)*q)/q;}if(cnt(e)==c){D mx=0;for(int i=0;i<N;i++)mx=max({mx,fabs(e.a[4*i+2]),fabs(e.a[4*i+3])});printf("few%d n=%d c=%d",d,N,c);for(int k=0;k<4*N;k++)printf(" %.*f",d,e.a[k]);printf("\n");fflush(stdout);got++;break;}}if(got>20)break;}
 fprintf(stderr,"digits %d tried %lld positions kept %lld got %d\n",d,n1,n2,got);}
