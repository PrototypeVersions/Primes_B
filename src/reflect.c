/* reflect.c -- large-X numerics for the reflected divisor weight
 *   W(n) = sum_{d|n, d^2<n} mu(d) log(n/d^2)
 * on z-rough squarefree n (all prime factors > z = X^theta).
 * Brackets [A,B] = sum_{m in I} A(m) B(m-2), I = (X/3, 2X/3].
 * P = log on primes, F = W on rough squarefree, E = F - P (even factor counts),
 * E2 = semiprime part, H = E - E2.
 * Usage: ./reflect X theta
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

#define BLK (1u<<23)
typedef long double LD;

static int cls_idx(int w){ return w==2?0: w==4?1: w==6?2: 3; } /* even classes */

int main(int argc,char**argv){
  if(argc<3){fprintf(stderr,"usage: %s X theta\n",argv[0]);return 1;}
  uint64_t X=(uint64_t)strtod(argv[1],0); double theta=atof(argv[2]);
  double L=log((double)X), z=pow((double)X,theta);
  uint64_t mlo=X/3+1, mhi=2*X/3, nlo=mlo-2, nhi=mhi;
  uint64_t sq=(uint64_t)sqrt((double)nhi)+2;
  /* primes up to sq */
  char *isc=calloc(sq+1,1); uint32_t *pr=malloc(sizeof(uint32_t)*(sq+1)); int np=0;
  for(uint64_t i=2;i<=sq;i++){ if(!isc[i]){pr[np++]=i; for(uint64_t j=i*i;j<=sq;j+=i)isc[j]=1;} }
  /* rough squarefree d in [2, sq]: mu(d), log d */
  int8_t *mu=calloc(sq+1,1); char *ok=malloc(sq+1); memset(ok,1,sq+1);
  for(uint64_t i=1;i<=sq;i++) mu[i]=1;
  for(int k=0;k<np;k++){ uint64_t p=pr[k];
    for(uint64_t j=p;j<=sq;j+=p){ mu[j]=-mu[j]; if((double)p<=z) ok[j]=0; }
    for(uint64_t j=p*p;j<=sq;j+=p*p) ok[j]=0; }
  uint32_t *dl=malloc(sizeof(uint32_t)*(sq+1)); int nd=0;
  for(uint64_t d=2;d<=sq;d++) if(ok[d]) dl[nd++]=d;
  /* finite main-term predictions from REFLECTION.md section 2 */
  double prodP=1, V2=1; LD Hphi=0, Hid=0; double sX=sqrt((double)X);
  for(int k=0;k<np && pr[k]<=z;k++){ double p=pr[k]; if(p>2){prodP*=1-1/(p-1); V2*=1-2/p;} else V2*=0.5; }
  for(uint64_t d=1; d<=(uint64_t)sX; d++){ if(d>1 && !ok[d]) continue;
    double f=1-2*log((double)d)/L; uint64_t ph=d, t=d;
    for(int k=0;k<np && (uint64_t)pr[k]*pr[k]<=t;k++) if(t%pr[k]==0){ph=ph/pr[k]*(pr[k]-1); while(t%pr[k]==0)t/=pr[k];}
    if(t>1) ph=ph/t*(t-1);
    Hphi+=mu[d]*f/ph; Hid+=mu[d]*f/d; }
  double Ilen=(double)(mhi-mlo+1), S=1.3203236316937391478556242;
  double A=S*Ilen, predFP=Ilen*L*prodP*(double)Hphi, predFF=Ilen*L*L*V2*(double)(Hid*Hid);

  uint64_t *rem=malloc(8*(size_t)BLK); uint8_t *om=malloc(BLK), *fl=malloc(BLK);
  int16_t *ac=malloc(2*(size_t)BLK); double *bl=malloc(8*(size_t)BLK);
  double *Fv=malloc(8*(size_t)BLK); int8_t *cv=malloc(BLK);
  LD T=0,FF=0,FP=0,PF=0,MM=0, EE[4][4]={{0}}, EP[4]={0}, PE[4]={0}, HPpos=0,HPneg=0,PHpos=0,PHneg=0;
  LD Ta=0,FFa=0,FPa=0,PFa=0,EEa=0, chowla=0, npairs=0;
  LD sP=0,sF=0,sE2=0,sH=0,sP2=0,sE22=0,sH2=0,sHabs=0;
  LD E22a=0, H2a=0; /* model energies (weighted by a, single variable on m) */
  long long sgn[12][3]; memset(sgn,0,sizeof sgn); double maxodd=0;
  uint64_t bstart=nlo;
  while(bstart<=nhi){
    uint64_t bend=bstart+BLK-1; if(bend>nhi) bend=nhi; uint64_t len=bend-bstart+1;
    for(uint64_t i=0;i<len;i++){rem[i]=bstart+i; om[i]=0; fl[i]=1; ac[i]=1; bl[i]=0;} /* fl bit0 rough, bit1 nonsquarefree */
    for(int k=0;k<np;k++){ uint64_t p=pr[k]; uint64_t f=(bstart+p-1)/p*p;
      if((double)p<=z){ for(uint64_t n=f;n<=bend;n+=p) fl[n-bstart]&=~1; continue; }
      for(uint64_t n=f;n<=bend;n+=p){ uint64_t i=n-bstart; if(!(fl[i]&1)) continue;
        uint64_t r=rem[i]/p; om[i]++; if(r%p==0){fl[i]|=2; while(r%p==0) r/=p;} rem[i]=r; } }
    for(uint64_t i=0;i<len;i++) if((fl[i]&1) && rem[i]>1) om[i]++;
    for(int k=0;k<nd;k++){ uint64_t d=dl[k]; int m_=mu[d]; double ld=m_*log((double)d);
      uint64_t f=(bstart+d-1)/d*d; if(f<d*d+1) f=((d*d+1)+d-1)/d*d; /* need d^2 < n */
      for(uint64_t n=f;n<=bend;n+=d){ uint64_t i=n-bstart; if(fl[i]!=1) continue; ac[i]+=m_; bl[i]+=ld; } }
    for(uint64_t i=0;i<len;i++){
      if(fl[i]!=1 || bstart+i<2){ cv[i]=0; Fv[i]=0; continue; }
      double ln=log((double)(bstart+i)); double w=ac[i]*ln-2*bl[i];
      cv[i]=om[i]; Fv[i]=w;
      if(om[i]>=3 && (om[i]&1)){ if(fabs(w)>maxodd) maxodd=fabs(w); Fv[i]=0; }
    }
    uint64_t mstart = bstart+2 > mlo ? bstart+2 : mlo;
    for(uint64_t m=mstart;m<=bend;m++){
      uint64_t i=m-bstart, j=i-2; int c1=cv[i], c2=cv[j];
      double F1=Fv[i], F2=Fv[j];
      double P1= c1==1?F1:0, P2= c2==1?F2:0;   /* W(p)=log p */
      double E1= (c1>=2 && !(c1&1))?F1:0, E2_= (c2>=2 && !(c2&1))?F2:0;
      int s1 = c1? ((c1&1)?-1:1):0, s2 = c2? ((c2&1)?-1:1):0;
      /* single-variable stats on m */
      sP+=P1; sF+=F1; sP2+=(LD)P1*P1;
      if(c1==2){ sE2+=E1; sE22+=(LD)E1*E1; } else if(c1>=4 && !(c1&1)){ sH+=E1; sH2+=(LD)E1*E1; sHabs+=fabs(E1); }
      if(c1>=2 && c1<12){ int k=c1; sgn[k][F1>1e-9?0:(F1<-1e-9?2:1)]++; }
      T+=(LD)P1*P2; FF+=(LD)F1*F2; FP+=(LD)F1*P2; PF+=(LD)P1*F2; MM+=(LD)s1*s2*F1*F2;
      if(E1!=0 && E2_!=0) EE[cls_idx(c1)][cls_idx(c2)]+=(LD)E1*E2_;
      if(E1!=0 && P2!=0){ EP[cls_idx(c1)]+=(LD)E1*P2; if(c1>=4){ if(E1>0)HPpos+=(LD)E1*P2; else HPneg+=(LD)E1*P2; } }
      if(P1!=0 && E2_!=0){ PE[cls_idx(c2)]+=(LD)P1*E2_; if(c2>=4){ if(E2_>0)PHpos+=(LD)P1*E2_; else PHneg+=(LD)P1*E2_; } }
      double a = (c1&&c2) ? 1.0 - (double)s1*s2 : 1.0;   /* parity model weight */
      if(c1&&c2){ chowla+=s1*s2; npairs+=1; }
      Ta+=a*(LD)P1*P2; FFa+=a*(LD)F1*F2; FPa+=a*(LD)F1*P2; PFa+=a*(LD)P1*F2; EEa+=a*(LD)E1*E2_;
    }
    if(bend==nhi) break;
    bstart=bend-1; /* overlap by 2 so m-2 is available */
  }
  LD EEt=0; for(int a=0;a<4;a++)for(int b=0;b<4;b++)EEt+=EE[a][b];
  printf("X=%.3g theta=%.3f z=%.2f  |I|=%.0f  A=S|I|=%.6g  max|W| on odd>=3: %.2e\n",(double)X,theta,z,Ilen,A,maxodd);
  printf("--- brackets / A ---\n");
  printf("T=[P,P]      %.5f\n",(double)(T/A));
  printf("[F,F]        %.5f   (finite main term %.5f, limit 4)\n",(double)(FF/A),predFF/A);
  printf("[F,P]        %.5f   (finite main term %.5f, limit 2)\n",(double)(FP/A),predFP/A);
  printf("[P,F]        %.5f\n",(double)(PF/A));
  printf("[E,E]        %.5f   ([E,E]-T = %.5f)\n",(double)(EEt/A),(double)((EEt-T)/A));
  printf("[Fmu,Fmu]    %.5f   (exact check: (MM-FF+2FP+2PF)/4A = %.5f)\n",(double)(MM/A),(double)((MM-FF+2*FP+2*PF)/(4*A)));
  printf("--- [E,E] by factor counts of (m, m-2), /A ---\n        m-2:   2        4        6       >=8\n");
  const char*nm[4]={"2  ","4  ","6  ",">=8"};
  for(int a=0;a<4;a++){ printf("m=%s ",nm[a]); for(int b=0;b<4;b++) printf(" %8.4f",(double)(EE[a][b]/A)); printf("\n"); }
  printf("--- [E,P] by class of m, /A:  2:%.4f 4:%.4f 6:%.4f >=8:%.4f   H+P %.4f H-P %.4f\n",
    (double)(EP[0]/A),(double)(EP[1]/A),(double)(EP[2]/A),(double)(EP[3]/A),(double)(HPpos/A),(double)(HPneg/A));
  printf("--- [P,E] by class of m-2, /A: 2:%.4f 4:%.4f 6:%.4f >=8:%.4f  PH+ %.4f PH- %.4f\n",
    (double)(PE[0]/A),(double)(PE[1]/A),(double)(PE[2]/A),(double)(PE[3]/A),(double)(PHpos/A),(double)(PHneg/A));
  printf("--- single-variable means on I: P %.4f F %.4f E2 %.4f H %.4f |H| %.4f\n",
    (double)(sP/Ilen),(double)(sF/Ilen),(double)(sE2/Ilen),(double)(sH/Ilen),(double)(sHabs/Ilen));
  printf("    energies /(|I| L): P^2 %.4f  E2^2 %.4f  H^2 %.4f  (limits 1, 0.7726, <=0.2274)\n",
    (double)(sP2/(Ilen*L)),(double)(sE22/(Ilen*L)),(double)(sH2/(Ilen*L)));
  printf("--- sign counts of W on I by factor count k (pos/zero/neg):");
  for(int k=2;k<12;k++) if(sgn[k][0]+sgn[k][1]+sgn[k][2]) printf("  k=%d:%lld/%lld/%lld",k,sgn[k][0],sgn[k][1],sgn[k][2]);
  printf("\n--- parity model a=1-mu(m)mu(m-2), /A: T_a %.5f [F,F]_a %.5f [F,P]_a %.5f [P,F]_a %.5f [E,E]_a %.5f\n",
    (double)(Ta/A),(double)(FFa/A),(double)(FPa/A),(double)(PFa/A),(double)(EEa/A));
  printf("    mean of mu(m)mu(m-2) over rough squarefree pairs: %.5f  (pairs %.0f)\n",(double)(chowla/npairs),(double)npairs);
  return 0;
}
