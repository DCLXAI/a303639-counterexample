// A303639 extension search (first program): n = a^2 + b^2 + B(c) + B(d), B(k) = binomial(2k+1, k), a <= b, c <= d.
// Scans [LO, HI) in segments of 2^30, covers n with the shifts <= 200000 using a bitmap of sums of two squares,
// then decides each remaining n exactly against the larger shifts.
// Independent of searcher/search.c and of search_range.c.  Usage: search_segment LO HI
// stderr reports, per segment, the "survivors": the n left uncovered by the shifts <= 200000.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
typedef uint64_t u64; typedef unsigned __int128 u128;
static u64 B[64]; static int nb;
static u64 isq(u64 x){u64 r=(u64)sqrt((double)x);while(r*r>x)r--;while((r+1)*(r+1)<=x)r++;return r;}
static uint32_t*P; static int np;
// is r a sum of two squares, i.e. does every prime p == 3 (mod 4) divide r to an even power? (complete trial division)
static int two(u64 r){if(r==0)return 1;while(!(r&1))r>>=1;if((r&3)==3)return 0;for(int i=0;i<np;i++){u64 p=P[i];if(p*p>r)break;if(r%p==0){int e=0;do{r/=p;e++;}while(r%p==0);if((p&3)==3&&(e&1))return 0;if((r&3)==3&&0)return 0;}}return !(r>1&&(r&3)==3);}
int main(int c,char**v){u64 LO=strtoull(v[1],0,10),HI=strtoull(v[2],0,10),SEG=(u64)1<<30;B[0]=1;for(int k=1;k<60;k++){u128 t=(u128)B[k-1]*(2*k+1)*(2*k);t/=(u128)k*(k+1);B[k]=(u64)t;nb=k+1;if(B[k]>HI)break;}
 uint32_t lim=(uint32_t)isq(HI)+2;uint8_t*s=calloc(lim+1,1);P=malloc(sizeof(uint32_t)*(lim/8+1000));for(uint32_t i=3;i<=lim;i+=2)if(!s[i]){P[np++]=i;for(u64 j=(u64)i*i;j<=lim;j+=2*i)s[j]=1;}
 // shift list in ascending order; the shifts <= W are applied with the bitmap
 int ns=0;static u64 S[2000];for(int i=0;i<nb;i++)for(int j=i;j<nb;j++){u64 t=B[i]+B[j];if(t<HI)S[ns++]=t;}for(int i=1;i<ns;i++){u64 t=S[i];int j=i-1;while(j>=0&&S[j]>t){S[j+1]=S[j];j--;}S[j+1]=t;}
 int m=0;for(int i=1;i<ns;i++)if(S[i]!=S[m])S[++m]=S[i];ns=m+1;u64 W=200000;int nw=0;while(nw<ns&&S[nw]<=W)nw++;
 fprintf(stderr,"shifts %d, window shifts %d, primes %d\n",ns,nw,np);u64 bits=SEG+W+128;u64*M=malloc(bits/8+64),*R=malloc(SEG/8+64);u64 exc=0,surv=0,tests=0;clock_t t0=clock();
 for(u64 L=LO;L<HI;L+=SEG){u64 E=L+SEG<HI?L+SEG:HI;u64 base=L>W?L-W:0;base&=~63ull;u64 top=E;u64 nbits=top-base;memset(M,0,nbits/8+64);
  u64 amax=isq(top-1);for(u64 a=0;a*a*2<top;a++){u64 aa=a*a;u64 lo=a;if(aa+a*a<base){u64 q=isq(base-aa);if(q*q<base-aa)q++;if(q>lo)lo=q;}u64 x=aa+lo*lo,b=lo;if(x<base)continue;x-=base;while(x<nbits){M[x>>6]|=1ull<<(x&63);x+=2*b+1;b++;}}
  u64 words=(E-L+63)>>6;memset(R,0,words*8);
  for(u64 blk=0;blk<words;blk+=4096){u64 we=blk+4096<words?blk+4096:words;for(int i=0;i<nw;i++){if(L<S[i]){for(u64 w=blk;w<we;w++){u64 r=0;for(int k=0;k<64;k++){u64 n=L+w*64+k;if(n>=S[i]&&n-S[i]>=base){u64 z=n-S[i]-base;if(M[z>>6]>>(z&63)&1)r|=1ull<<k;}}R[w]|=r;}continue;}
    u64 off=L-S[i]-base;u64 o=off>>6;int sh=off&63;if(sh==0)for(u64 w=blk;w<we;w++)R[w]|=M[w+o];else for(u64 w=blk;w<we;w++)R[w]|=(M[w+o]>>sh)|(M[w+o+1]<<(64-sh));}}
  for(u64 w=0;w<words;w++){u64 z=~R[w];while(z){int k=__builtin_ctzll(z);z&=z-1;u64 n=L+w*64+k;if(n>=E||n<2)continue;surv++;int ok=0;for(int i=nw;i<ns&&S[i]<=n;i++){tests++;if(two(n-S[i])){ok=1;break;}}if(!ok){exc++;printf("EXCEPTION %llu\n",(unsigned long long)n);fflush(stdout);}}}
  fprintf(stderr,"done < %llu  survivors %llu tests %llu exceptions %llu  %.0fs\n",(unsigned long long)E,(unsigned long long)surv,(unsigned long long)tests,(unsigned long long)exc,(double)(clock()-t0)/CLOCKS_PER_SEC);}
 printf("RANGE %llu %llu exceptions %llu\n",(unsigned long long)LO,(unsigned long long)HI,(unsigned long long)exc);return 0;}
