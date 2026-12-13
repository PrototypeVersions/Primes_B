/* limit_means.c -- theta->0 limits of the per-integer means of W on k-factor integers.
 * Mean over n~X of W(n)/L restricted to n with k prime factors, all > X^theta, is
 *   M_k = (1/k!) * Int_{t_i>theta, sum t_i=1} w_k(t) dt_1..dt_{k-1} / prod_i t_i,
 *   w_k(t) = sum_{S} (-1)^{|S|} (1 - 2 t_S)_+ .
 * Monte Carlo in u_i = log t_i (i<k), uniform on [log theta, 0].
 * Reports M_k, its positive and negative parts, with standard errors.
 * Usage: ./limit_means theta samples kmax
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
static uint64_t s[2]={0x9E3779B97F4A7C15ull,0xD1B54A32D192ED03ull};
static inline uint64_t nx(void){uint64_t s1=s[0];const uint64_t s0=s[1];s[0]=s0;s1^=s1<<23;s[1]=s1^s0^(s1>>17)^(s0>>26);return s[1]+s0;}
static inline double U(void){return (nx()>>11)*(1.0/9007199254740992.0);}
int main(int c,char**v){
  double th=atof(v[1]); long N=atol(v[2]); int kmax=atoi(v[3]);
  double lt=log(th); double tot=0, totp=0, totn=0;
  for(int k=2;k<=kmax;k+=1){
    double fact=1; for(int i=2;i<=k;i++) fact*=i;
    double vol=pow(-lt,k-1);
    double sp=0,sp2=0,sn=0,sn2=0; double t[32], sub[1<<16];
    for(long it=0;it<N;it++){
      double sum=0; for(int i=0;i<k-1;i++){ t[i]=exp(lt*U()); sum+=t[i]; }
      t[k-1]=1-sum; if(t[k-1]<=th) continue;
      /* subset sums via Gray code-free DP */
      sub[0]=0; double w=1; /* empty set term: (1-0)_+ = 1 */
      for(int i=0;i<k;i++){ int base=1<<i; for(int j=0;j<base;j++){ double ss=sub[j]+t[i]; sub[base+j]=ss;
          int pc=__builtin_popcount(base+j); double h=1-2*ss; if(h>0) w+= (pc&1)? -h : h; } }
      double val=w/t[k-1]*vol/fact; /* integrand / sampling density */
      if(val>0){sp+=val;sp2+=val*val;} else {sn+=val;sn2+=val*val;}
    }
    double mp=sp/N, mn=sn/N, m=mp+mn;
    double se=sqrt(((sp2+sn2)/N - m*m)/N);
    printf("k=%2d  mean %+.5f  (pos %+.5f, neg %+.5f)  se %.5f\n",k,m,mp,mn,se);
    tot+=m; if(k>=4){ totp+=mp; totn+=mn; }
  }
  printf("SUM k>=2: %+.5f (limit 1)   H=k>=4: mean %+.5f  H+ %+.5f  H- %+.5f  |H| %.5f\n",tot,totp+totn,totp,totn,totp-totn);
  return 0;
}
