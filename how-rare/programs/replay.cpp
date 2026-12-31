// replay saved throws in quadruple precision (__float128) and compare the count with double precision. args: n, reads .smp lines
#include <cstdio>
#include <cstdlib>
#include <quadmath.h>
#ifndef DIM
#define DIM 2
#endif
template<class D> D sq(D);template<> double sq(double x){return __builtin_sqrt(x);}template<> __float128 sq(__float128 x){return sqrtq(x);}
int N;
template<class D> int run(const double*a,int dir,int*w,double&mar){D x[9][DIM],v[9][DIM];int c=0,lp=-1,lq=-1;for(int i=0;i<N;i++)for(int k=0;k<DIM;k++){x[i][k]=a[i*2*DIM+k];v[i][k]=(D)dir*a[i*2*DIM+DIM+k];}
 while(c<400){D bt=-1;int p=-1,q=-1;for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){if(i==lp&&j==lq)continue;D b=0,vv=0,rr=0;for(int k=0;k<DIM;k++){D dx=x[i][k]-x[j][k],dv=v[i][k]-v[j][k];b+=dx*dv;vv+=dv*dv;rr+=dx*dx;}if(!(b<0))continue;D e=b*b-vv*(rr-1);double m=(double)(e/(b*b+vv*rr));if(m<0)m=-m;if(m<mar)mar=m;if(!(e>0))continue;D t=(rr-1)/(-b+sq<D>(e));if(t<0)t=0;if(p<0||t<bt){bt=t;p=i;q=j;}}
  if(p<0)break;for(int i=0;i<N;i++)for(int k=0;k<DIM;k++)x[i][k]+=v[i][k]*bt;D s=0,rr=0;for(int k=0;k<DIM;k++){D r=x[p][k]-x[q][k];rr+=r*r;s+=r*(v[p][k]-v[q][k]);}s/=rr;for(int k=0;k<DIM;k++){D r=x[p][k]-x[q][k];v[p][k]-=s*r;v[q][k]+=s*r;}
  w[c++]=p*9+q;lp=p;lq=q;}return c;}
int main(int c,char**v){N=atoi(v[1]);int k;long tot=0,same=0,word=0,cnt=0;double worst=1;static int w1[500],w2[500];while(scanf("%d",&k)==1){double a[9*2*DIM];for(int i=0;i<2*DIM*N;i++)if(scanf("%lf",a+i)!=1)return 1;int s1=0,s2=0,ok=1;double m;
 for(int dir=1;dir>=-1;dir-=2){double md=1,mq=1;int c1=run<double>(a,dir,w1,md),c2=run<__float128>(a,dir,w2,mq);s1+=c1;s2+=c2;if(c1!=c2)ok=0;else for(int i=0;i<c1;i++)if(w1[i]!=w2[i])ok=0;if(mq<worst)worst=mq;}
 tot++;same+=s1==s2;cnt+=s2==k;word+=ok;if(s2!=k)printf("  differs: saved %d double %d quad %d\n",k,s1,s2);}
 printf("n=%d d=%d throws %ld, quad count = saved count %ld, same order in double and quad %ld, smallest relative margin %.1e\n",N,DIM,tot,cnt,word,worst);}
