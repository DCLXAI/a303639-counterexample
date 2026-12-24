// A303639 exhaustive range search (second program). Finds every n in [LO, HI) with a(n) = 0, i.e. not of the form
// a^2 + b^2 + B(c) + B(d) with B(k) = binomial(2k+1, k), 0 <= a <= b, 0 <= c <= d.
//   gcc -O3 -march=native -o search_range search_range.c -lm
//   ./search_range LO HI       scans [LO, HI); prints "EXCEPTION n" for each exception and a final "RANGE ..." line
//   ./search_range LO HI CAP   check mode: applies only the shifts <= CAP and prints each n they leave uncovered as
//                              "S n" (compare with crosscheck_factoring.c)
// Method. For each block of 2^22 values of n (small enough to stay in cache), the sums of two squares a^2 + b^2 are
// marked in a bitmap, each a resuming at its next b. The shifts B(c) + B(d) <= W = 2,704,156 are applied by OR-ing
// shifted copies of the bitmap (the previous block is kept for this). Each n left uncovered is then tested against
// the larger shifts one by one. The test is exact: after trial division by small primes, the primality of the
// cofactor is decided by Miller-Rabin with bases 2, 3, 5, 7, 11, 13, 17, which is deterministic below 3.4*10^14.
// An n for which no representation is found is re-checked against every shift by complete trial division before
// it is reported.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
typedef uint64_t u64; typedef unsigned __int128 u128; typedef uint32_t u32;
#define LG 22
#define BLK (1ull<<LG)
#define BW (BLK/64)
#define W 2704156ull            // 2*B(11) = 2*1352078
static u64 M[2*BW+2], R[BW]; static u64 B[40], S[2000], big[2000]; static int nS, nbig; static u32 PR[500000]; static int np;
static u64 isq(u64 x){ u64 r=(u64)sqrtl((long double)x); while(r*r>x) r--; while((r+1)*(r+1)<=x) r++; return r; }
static int two_full(u64 r){ if(!r) return 1; r>>=__builtin_ctzll(r); if((r&3)==3) return 0; for(int i=0;i<np;i++){ u64 p=PR[i]; if(p*p>r) break; if(r%p==0){ int e=0; do{r/=p;e++;}while(r%p==0); if((e&1)&&(p&3)==3) return 0; } } return !(r>1&&(r&3)==3); }
static inline u64 redc(u128 t,u64 n,u64 ni){ u64 m=(u64)t*ni; u64 x=(u64)((t+(u128)m*n)>>64); return x>=n?x-n:x; } // n < 2^63
static int prime(u64 n){ // odd n < 3.4*10^14
  static const int A[7]={2,3,5,7,11,13,17}; for(int i=1;i<7;i++){ if(n%A[i]==0) return n==(u64)A[i]; } if(n<361) return n>1;
  u64 ni=n; for(int i=0;i<5;i++) ni*=2-n*ni; ni=-ni; u64 one=(u64)((((u128)1)<<64)%n), r2=(u64)(((u128)one*one)%n), mo=n-one, d=n-1; int s=__builtin_ctzll(d); d>>=s;
  for(int i=0;i<7;i++){ u64 a=redc((u128)A[i]*r2,n,ni), x=one; for(u64 e=d;e;e>>=1){ if(e&1) x=redc((u128)x*a,n,ni); a=redc((u128)a*a,n,ni);} if(x==one||x==mo) continue; int ok=0; for(int j=1;j<s;j++){ x=redc((u128)x*x,n,ni); if(x==mo){ok=1;break;} } if(!ok) return 0; } return 1; }
// 1: proven a sum of two squares, 0: proven not, -1: unknown (composite cofactor)
static int quick(u64 r){ if(!r) return 1; r>>=__builtin_ctzll(r); if((r&3)==3) return 0; for(int i=0;i<60;i++){ u64 p=PR[i]; if(p*p>r) return !(r>1&&(r&3)==3); if(r%p==0){ int e=0; do{r/=p;e++;}while(r%p==0); if((e&1)&&(p&3)==3) return 0; } } if(r==1) return 1; if((r&3)==3) return 0; return prime(r)?1:-1; }
int main(int c,char**v){ u64 wcap=c>3?strtoull(v[3],0,10):W; int show=c>3; u64 LO=strtoull(v[1],0,10), HI=strtoull(v[2],0,10); int k=0; for(u128 t=1;t<HI;k++){ B[k]=(u64)t; t=t*(2*k+3)*(2*k+2)/((u128)(k+1)*(k+2)); }
  for(int i=0;i<k;i++) for(int j=i;j<k;j++){ u64 s=B[i]+B[j]; if(s<=wcap) S[nS++]=s; else if(s<HI) big[nbig++]=s; }
  for(int i=1;i<nS;i++){u64 t=S[i];int j=i-1;while(j>=0&&S[j]>t){S[j+1]=S[j];j--;}S[j+1]=t;} int m=0; for(int i=1;i<nS;i++) if(S[i]!=S[m]) S[++m]=S[i]; nS=m+1;
  for(int i=1;i<nbig;i++){u64 t=big[i];int j=i-1;while(j>=0&&big[j]>t){big[j+1]=big[j];j--;}big[j+1]=t;} m=0; for(int i=1;i<nbig;i++) if(big[i]!=big[m]) big[++m]=big[i]; if(nbig) nbig=m+1;
  u64 lim=isq(HI)+2; char*sv=calloc(lim+1,1); for(u64 i=3;i<=lim;i+=2){ if(!sv[i]){ PR[np++]=(u32)i; for(u64 j=i*i;j<=lim;j+=2*i) sv[j]=1; } } free(sv);
  u64 b0=(LO>>LG)<<LG, st=b0>=BLK?b0-BLK:0;            // start one block early, so that the bitmap holds the W values below the first block
  u64 cap=isq(HI/2)+3; u32*bb=malloc(cap*4), *ps=malloc(cap*4); u64 na=0;     // per a: the next b, and the position of a^2 + b^2 relative to the block start
  while(na<cap && 2*na*na<st){ u64 b=isq(st-na*na); if(na*na+b*b<st) b++; if(b<na) b=na; bb[na]=(u32)b; ps[na]=(u32)(na*na+b*b-st); na++; }
  u64 nsurv=0,nq=0,nfull=0,nex=0; double T0=clock(); int step=0;
  memset(M,0,sizeof M);
  for(u64 base=st; base<HI; base+=BLK){ u64*cur=M+BW; memcpy(M,cur,BW*8); memset(cur,0,BW*8); u64 end=base+BLK;
    while(na<cap && 2*na*na<end){ bb[na]=(u32)na; ps[na]=(u32)(2*na*na-base); na++; }
    for(u64 a=0;a<na;a++){ u32 p=ps[a], b=bb[a]; while(p<BLK){ cur[p>>6]|=1ull<<(p&63); p+=2*b+1; b++; } ps[a]=p-(u32)BLK; bb[a]=b; }
    if(end<=LO) continue;
    for(u64 t=0;t<BW;t+=512){ u64*r=R+t; memset(r,0,512*8); for(int i=0;i<nS;i++){ u64 s=S[i]; long q=(long)(BLK+t*64)-(long)s; long w=q>>6; int o=q&63; const u64*x=M+w; if(o) for(int z=0;z<512;z++) r[z]|=(x[z]>>o)|(x[z+1]<<(64-o)); else for(int z=0;z<512;z++) r[z]|=x[z]; } }
    for(u64 w=0;w<BW;w++){ u64 z=~R[w]; while(z){ int o=__builtin_ctzll(z); z&=z-1; u64 n=base+w*64+o; if(n<LO||n>=HI||n<2) continue; nsurv++; if(show){ printf("S %llu\n",(unsigned long long)n); continue; } int ok=0; 
        for(int i=0;i<nbig&&big[i]<=n;i++){ nq++; if(quick(n-big[i])==1){ok=1;break;} }
        if(!ok){ nfull++; for(int i=0;i<nS&&S[i]<=n&&!ok;i++) ok=two_full(n-S[i]); for(int i=0;i<nbig&&big[i]<=n&&!ok;i++) ok=two_full(n-big[i]); }
        if(!ok){ nex++; printf("EXCEPTION %llu\n",(unsigned long long)n); fflush(stdout); } } }
    if((++step&1023)==0){ fprintf(stderr,"done < %llu  surv %llu quick %llu full %llu exc %llu  %.0fs\n",(unsigned long long)end,(unsigned long long)nsurv,(unsigned long long)nq,(unsigned long long)nfull,(unsigned long long)nex,(clock()-T0)/CLOCKS_PER_SEC); fflush(stderr); } }
  printf("RANGE %llu %llu exceptions %llu  survivors %llu full %llu  %.0fs\n",(unsigned long long)LO,(unsigned long long)HI,(unsigned long long)nex,(unsigned long long)nsurv,(unsigned long long)nfull,(clock()-T0)/CLOCKS_PER_SEC); }
