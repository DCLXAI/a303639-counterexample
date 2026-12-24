// Cross-check for the check mode of search_range.c. Prints "S n" for each n in [LO, HI) not covered by any shift
// B(c) + B(d) <= CAP, using only trial division (no bitmap).  Usage: crosscheck_factoring LO HI CAP
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef uint64_t u64; static uint32_t P[400000]; static int np;
static int two(u64 r){ if(!r) return 1; while(!(r&1)) r>>=1; if((r&3)==3) return 0; for(int i=0;i<np;i++){ u64 p=P[i]; if(p*p>r) break; if(r%p==0){ int e=0; do{r/=p;e++;}while(r%p==0); if((e&1)&&(p&3)==3) return 0; } } return !(r>1&&(r&3)==3); }
int main(int c,char**v){ u64 lo=strtoull(v[1],0,10),hi=strtoull(v[2],0,10),cap=strtoull(v[3],0,10); for(uint32_t i=3;i<4000000&&np<400000;i+=2){int ok=1; for(int j=0;j<np&&(u64)P[j]*P[j]<=i;j++) if(i%P[j]==0){ok=0;break;} if(ok)P[np++]=i;}
 u64 B[40]; int k=0; for(unsigned __int128 t=1;t<=hi;k++){B[k]=(u64)t; t=t*(2*k+3)*(2*k+2)/((unsigned __int128)(k+1)*(k+2));}
 for(u64 n=lo;n<hi;n++){ int ok=0; for(int i=0;i<k&&!ok;i++)for(int j=i;j<k&&!ok;j++){u64 s=B[i]+B[j]; if(s<=cap&&s<=n) ok=two(n-s);} if(!ok) printf("S %llu\n",(unsigned long long)n);} }
