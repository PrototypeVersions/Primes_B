/* counterfeit.c -- which parity counterfeits survive fixed-residue two-point Chowla?
 *
 * Each model reweights m in I=(X/3,2X/3] by a(m) >= 0:
 *   truth      a = 1
 *   standard   a = 1 - lam(m) lam(m-2)               (Selberg-type parity model)
 *   band       a = 1 - g(m) g(m-2),  g = lam * chi,
 *              chi(n) = +1 if no prime in [Y, Y^2) divides n, else -1
 *              (the band sign of Primes_A/PARITY_TEST.md, here at the literal shift 2)
 * Both counterfeits give zero weight to every twin pair (primes in I lie above Y^2).
 * Columns:
 *   T/A                 weighted twin sum / (S |I|)
 *   lam-Chowla          max over k,a<=10 of |weighted mean of lam(m)lam(m-2)| on {k|m, a|m-2}
 *                       (what the reported fixed-residue two-point Chowla theorem controls)
 *   f-Chowla            weighted mean of f(m)f(m-2), f = Liouville of the part of n above 100
 *                       (another multiplicative function; truth has a small main term)
 *   g-Chowla            weighted mean of g(m)g(m-2) (g is NOT multiplicative)
 *   type-I              weighted count / true count on {d|m, e|m-2}
 *   primes-in-AP        weighted / true sum of log(m-2) over m-2 prime, d|m
 * Usage: ./counterfeit X Y
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#define BLK (1u<<23)
#define NM 3
typedef long double LD;
int main(int argc,char**argv){
  uint64_t X=(uint64_t)strtod(argv[1],0); double Y=atof(argv[2]), yf=100;
  uint64_t mlo=X/3+1,mhi=2*X/3,nlo=mlo-2,nhi=mhi, sq=(uint64_t)sqrt((double)nhi)+2;
  char*c=calloc(sq+1,1); uint32_t*pr=malloc(4*(sq+1)); int np=0;
  for(uint64_t i=2;i<=sq;i++) if(!c[i]){pr[np++]=i; for(uint64_t j=i*i;j<=sq;j+=i)c[j]=1;}
  uint64_t*rem=malloc(8*(size_t)BLK); uint8_t*om=malloc(BLK),*omf=malloc(BLK),*band=malloc(BLK),*isp=malloc(BLK);
  int CK[]={1,2,3,4,5,6,7,8,9,10}; const int nCK=10;
  int DE[][2]={{1,1},{3,5},{11,13},{101,103},{1009,1013},{97,89}}; const int nDE=6;
  int BV[]={1,3,11,101,1009}; const int nBV=5;
  LD T[NM]={0}, cn[NM][10][10]={{{0}}}, cd[NM][10][10]={{{0}}}, fch[NM]={0}, gch[NM]={0}, wsum[NM]={0};
  LD den[NM][6]={{0}}, de0[6]={0}, bv[NM][5]={{0}}, bv0[5]={0};
  uint64_t bstart=nlo;
  while(bstart<=nhi){
    uint64_t bend=bstart+BLK-1; if(bend>nhi)bend=nhi; uint64_t len=bend-bstart+1;
    for(uint64_t i=0;i<len;i++){rem[i]=bstart+i; om[i]=0; omf[i]=0; band[i]=0;}
    for(int k=0;k<np;k++){ uint64_t p=pr[k]; uint64_t f=(bstart+p-1)/p*p; int inb=(p>=Y && p<Y*Y), big=(p>yf);
      for(uint64_t n=f;n<=bend;n+=p){ uint64_t i=n-bstart; if(inb) band[i]=1;
        do{ rem[i]/=p; om[i]++; if(big) omf[i]++; }while(rem[i]%p==0); } }
    for(uint64_t i=0;i<len;i++){ uint64_t n=bstart+i;
      if(rem[i]>1){ om[i]++; omf[i]++; if(rem[i]>=Y && rem[i]<Y*Y) band[i]=1; }
      isp[i]=(om[i]==1 && rem[i]==n); }
    uint64_t ms=bstart+2>mlo?bstart+2:mlo;
    for(uint64_t m=ms;m<=bend;m++){ uint64_t i=m-bstart,j=i-2;
      double l1=(om[i]&1)?-1:1, l2=(om[j]&1)?-1:1, ll=l1*l2;
      double f1=(omf[i]&1)?-1:1, f2=(omf[j]&1)?-1:1;
      double g1=l1*(band[i]?-1:1), g2=l2*(band[j]?-1:1);
      double a[NM]={1.0, 1.0-ll, 1.0-g1*g2};
      double PP=(isp[i]&&isp[j])? log((double)m)*log((double)(m-2)):0, P2=isp[j]? log((double)(m-2)):0;
      for(int s=0;s<NM;s++){
        T[s]+=a[s]*PP; fch[s]+=a[s]*f1*f2; gch[s]+=a[s]*g1*g2; wsum[s]+=a[s];
        for(int u=0;u<nCK;u++) if(m%CK[u]==0) for(int v=0;v<nCK;v++) if((m-2)%CK[v]==0){ cn[s][u][v]+=a[s]*ll; cd[s][u][v]+=a[s]; }
        for(int q=0;q<nDE;q++) if(m%DE[q][0]==0 && (m-2)%DE[q][1]==0){ den[s][q]+=a[s]; if(!s) de0[q]+=1; }
        for(int q=0;q<nBV;q++) if(P2>0 && m%BV[q]==0){ bv[s][q]+=a[s]*P2; if(!s) bv0[q]+=P2; }
      }
    }
    if(bend==nhi)break; bstart=bend-1;
  }
  double A=1.3203236316937391*(double)(mhi-mlo+1);
  const char*nm[NM]={"truth   ","standard","band    "};
  printf("X=%.3g  band [%g, %g)\n",(double)X,Y,Y*Y);
  printf("model      T/A     lam-Chowla  f-Chowla  g-Chowla | type-I ratio (d,e):");
  for(int q=0;q<nDE;q++) printf(" (%d,%d)",DE[q][0],DE[q][1]);
  printf(" | primes-in-AP ratio d:"); for(int q=0;q<nBV;q++) printf(" %d",BV[q]); printf("\n");
  for(int s=0;s<NM;s++){
    double mx=0; for(int u=0;u<nCK;u++)for(int v=0;v<nCK;v++) if(cd[s][u][v]>0){double r=fabs((double)(cn[s][u][v]/cd[s][u][v])); if(r>mx)mx=r;}
    printf("%s %7.4f   %8.4f   %+8.4f  %+8.4f |",nm[s],(double)(T[s]/A),mx,(double)(fch[s]/wsum[s]),(double)(gch[s]/wsum[s]));
    for(int q=0;q<nDE;q++) printf(" %.4f",(double)(den[s][q]/de0[q]));
    printf(" |"); for(int q=0;q<nBV;q++) printf(" %.4f",(double)(bv[s][q]/bv0[q])); printf("\n");
  }
  return 0;
}
