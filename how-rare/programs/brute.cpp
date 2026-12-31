// direct count: throw n balls at random, count all collisions. args: n share throws seed   prints how many throws had exactly k collisions
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <random>
#include <cstring>
#include "dyn.h"
int main(int c,char**v){N=atoi(v[1]);D share=atof(v[2]);long long T=atoll(v[3]);std::mt19937_64 g(atoi(v[4]));std::normal_distribution<D>G;std::uniform_real_distribution<D>U(-1,1);
 D R=0.5*pow(N/share,1.0/DIM),Rc=R-0.5;long long h[402]={0};
 for(long long t=0;t<T;t++){D a[NC];int ok;do{ok=1;for(int i=0;i<N&&ok;i++){D r;do{r=0;for(int k=0;k<DIM;k++){D z=Rc*U(g);a[i*2*DIM+k]=z;r+=z*z;}}while(r>Rc*Rc);for(int j=0;j<i&&ok;j++){r=0;for(int k=0;k<DIM;k++){D d=a[i*2*DIM+k]-a[j*2*DIM+k];r+=d*d;}if(r<1)ok=0;}}}while(!ok);
  for(int i=0;i<N;i++)for(int k=0;k<DIM;k++)a[i*2*DIM+DIM+k]=G(g);
  h[run(a,1,0,0)+run(a,-1,0,0)]++;}
 printf("n=%d d=%d share=%g throws=%lld :",N,DIM,share,T);for(int k=0;k<40;k++)printf(" %lld",h[k]);printf("\n");}
