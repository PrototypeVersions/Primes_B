/* abs_mass_limit.c -- theta = 0 limits of the absolute mass A_k (and signed mean M_k) of W on k-factor integers.
 * Importance sampling: t ~ Dirichlet(1/2,...,1/2); weight = Gamma(1/2)^k/Gamma(k/2) * prod t^{-1/2}.
 * w_k(t) = sum_S (-1)^|S| (1 - 2 t_S)_+ .  Usage: ./abs_mass_limit kmin kmax ops_per_k  (k steps by 2) */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
static uint64_t s[2]={0x9E3779B97F4A7C15ull,0x2545F4914F6CDD1Dull};
static inline uint64_t nx(void){uint64_t s1=s[0];const uint64_t s0=s[1];s[0]=s0;s1^=s1<<23;s[1]=s1^s0^(s1>>17)^(s0>>26);return s[1]+s0;}
static inline double U(void){return ((nx()>>11)+0.5)*(1.0/9007199254740992.0);}
static double gauss(void){ return sqrt(-2*log(U()))*cos(6.283185307179586*U()); }
int main(int c,char**v){
  int kmin=atoi(v[1]), kmax=atoi(v[2]); double ops=atof(v[3]);
  static double sub[1<<24]; double t[64];
  double totA=0,totM=0,totA4=0;
  for(int k=kmin;k<=kmax;k+=2){ s[0]^=(uint64_t)k*0x9E3779B97F4A7C15ull;
    long N=(long)(ops/(double)(1L<<k)); if(N<20000) N=20000;
    double lg=k*lgamma(0.5)-lgamma(k/2.0)-lgamma(k+1.0);
    double sa=0,sa2=0,sm=0;
    for(long it=0;it<N;it++){
      double S=0; for(int i=0;i<k;i++){ double z=gauss(); t[i]=0.5*z*z; S+=t[i]; }
      double lw=0; for(int i=0;i<k;i++){ t[i]/=S; lw+=-0.5*log(t[i]); }
      sub[0]=0; double w=1;
      for(int i=0;i<k;i++){ int b=1<<i; for(int j=0;j<b;j++){ double ss=sub[j]+t[i]; sub[b+j]=ss; double h=1-2*ss;
          if(h>0) w+= (__builtin_popcount(b+j)&1)? -h: h; } }
      double wt=exp(lw+lg);
      sa+=fabs(w)*wt; sa2+=w*w*wt*wt; sm+=w*wt;
    }
    double A=sa/N, M=sm/N, se=sqrt((sa2/N-A*A)/N);
    printf("k=%2d N=%9ld  A_k=%.5f  (se %.5f)   M_k=%+.5f\n",k,N,A,se,M); fflush(stdout);
    totA+=A; totM+=M; if(k>=4) totA4+=A;
  }
  printf("sum_k M_k = %.4f (should be 1)   sum_{k>=4} A_k = %.4f  (truncated at kmax)\n",totM,totA4);
}
