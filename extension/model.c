// Heuristic model for the expected number of exceptions per interval. Samples n uniformly in each interval and
// averages P(every pair fails), applying pair by pair the exact local factor at 2 and at each prime p == 3 (mod 4)
// up to 131.  Usage: model NS CAL CAP [breakpoints ...]
//   ./model 20000000 1.0 0 1e8 2e9 1e10 5.1e10 1e11 3e11 1e12 3e12 1e13   expected exceptions per interval (NOTE 4.4)
//   ./model 3000000 1.0 0 1e8 2e9 3e11 1e12 3e12 1e13               the smaller run compared in extension/README.md
//   ./model 3000000 1.0 200000      only the shifts <= 2*10^5: compare with the survivors of search_segment.c
//   Without breakpoints the intervals are 1e8 4e8 2e9 1e10 5.1e10 1e11 3e11 1e12 1e13 1e14. The sampler is seeded, so
//   the output is reproducible; the "+-" figures are one standard error of the Monte Carlo mean.
// d(r) = base(r) * 2[odd part of r == 1 mod 4] * prod_{p == 3 mod 4, p <= 131} f_p, with f_p = 0 if p || r, 1 if p^2 | r
//        and 1 + 1/p if p does not divide r; base(r) = CAL * 0.7642/sqrt(ln r) * (1 + 0.0819/ln r) (Landau-Ramanujan)
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
typedef uint64_t u64;
static u64 sd=88172645463325252ull; static inline u64 rn(void){sd^=sd<<13;sd^=sd>>7;sd^=sd<<17;return sd;}
static const int Pr[]={3,7,11,19,23,31,43,47,59,67,71,79,83,103,107,127,131}; enum{NP=17};
int main(int c,char**v){ int NS=atoi(v[1]); double cal=atof(v[2]); u64 cap=strtoull(v[3],0,10); // CAP: ignore the shifts above CAP (validation runs); 0 = use all shifts
 u64 B[45]; int k=0; for(unsigned __int128 t=1;k<30;k++){B[k]=(u64)t; t=t*(2*k+3)*(2*k+2)/((unsigned __int128)(k+1)*(k+2));}
 double lo[32]={1e8,4e8,2e9,1e10,5.1e10,1e11,3e11,1e12,1e13,1e14},cum=0; int nb=10; if(c>5){ nb=0; for(int q=4;q<c&&nb<32;q++) lo[nb++]=atof(v[q]); } 
 for(int b=0;b+1<nb;b++){ double L=lo[b],H=lo[b+1]; double s=0,s2=0,mx=0;
  static u64 S[2000]; int ns=0; for(int i=0;i<30;i++)for(int j=i;j<30;j++){u64 t=B[i]+B[j]; if(t<H&&(!cap||t<=cap))S[ns++]=t;} for(int i=1;i<ns;i++){u64 t=S[i];int j=i-1;while(j>=0&&S[j]>t){S[j+1]=S[j];j--;}S[j+1]=t;} int m=0; for(int i=1;i<ns;i++)if(S[i]!=S[m])S[++m]=S[i]; ns=m+1;
  static int sm[2000][NP]; for(int i=0;i<ns;i++)for(int q=0;q<NP;q++)sm[i][q]=S[i]%(Pr[q]*Pr[q]);
  for(int z=0;z<NS;z++){ u64 n=(u64)L+rn()%((u64)H-(u64)L); /* integer sampling: the same n whatever the compiler flags */ int nm[NP]; for(int q=0;q<NP;q++)nm[q]=n%(Pr[q]*Pr[q]); double P=1;
   for(int i=0;i<ns&&S[i]<=n;i++){ u64 r=n-S[i]; if(!r){P=0;break;} u64 o=r>>__builtin_ctzll(r); if((o&3)==3)continue; double lx=log((double)r+2); double d=cal*0.7642236535892206/sqrt(lx)*(1+0.081948659/lx)*2; int dead=0;
     for(int q=0;q<NP;q++){int p=Pr[q],w=nm[q]-sm[i][q]; if(w<0)w+=p*p; if(w%p){d*=1+1.0/p;}else if(w){dead=1;break;}} if(dead)continue; if(d>0.999)d=0.999; P*=1-d; if(P<1e-17){P=0;break;} }
   s+=P;s2+=P*P;if(P>mx)mx=P; }
  double mean=s/NS,se=sqrt((s2/NS-mean*mean)/NS); cum+= (L>=2e9)?mean*(H-L):0; printf("[%g,%g) mean P %.3e +- %.1e  expected %.4g +- %.2g  (largest single-sample share %.2f)%s\n",L,H,mean,se,mean*(H-L),se*(H-L),mx/s,L>=2e9?"":"  (already searched)"); fflush(stdout);} printf("sum from 2e9: %.4g\n",cum); }
