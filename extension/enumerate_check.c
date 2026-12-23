// No factoring: for each n and each pair (c, d) with B(c) + B(d) <= n, scan a = 0, 1, ... and test whether
// n - B(c) - B(d) - a^2 is a perfect square.  Usage: enumerate_check n [n ...]
// For an exception the second count is 0; for its neighbours n - 1 and n + 1 it is positive.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
typedef uint64_t u64; static u64 isq(u64 x){u64 r=(u64)sqrtl((long double)x); while(r*r>x)r--; while((r+1)*(r+1)<=x)r++; return r;}
int main(int c,char**v){ for(int q=1;q<c;q++){ u64 n=strtoull(v[q],0,10),B[40]; int k=0; for(unsigned __int128 t=1;t<=n;k++){B[k]=(u64)t; t=t*(2*k+3)*(2*k+2)/((unsigned __int128)(k+1)*(k+2));}
 int pairs=0,hit=0; for(int i=0;i<k;i++)for(int j=i;j<k;j++){ if(B[i]+B[j]>n)break; pairs++; u64 r=n-B[i]-B[j],b=isq(r); for(u64 a=0;2*a*a<=r;a++){ while(a*a+b*b>r)b--; if(a*a+b*b==r){hit++;break;} } } printf("n=%llu  pairs %d, pairs leaving a sum of two squares %d\n",(unsigned long long)n,pairs,hit); } }
