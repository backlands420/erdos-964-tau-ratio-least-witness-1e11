#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <omp.h>
#define LIM 10000000000ULL
#define SEG (1u<<18)
static uint32_t pr[10000]; static int np;
static void mkprimes(void){ static char c[100200]; for(int i=2;i<100200;i++){ if(!c[i]){ pr[np++]=i; for(int j=i*2;j<100200;j+=i)c[j]=1;} } }
// tau for a..a+len-1
static void seg(uint64_t a,uint32_t len,uint64_t*rem,uint16_t*tau){
  for(uint32_t i=0;i<len;i++){rem[i]=a+i;tau[i]=1;}
  for(int k=0;k<np;k++){ uint32_t p=pr[k]; if((uint64_t)p*p>a+len-1 && 0) break;
    uint64_t m=((a+p-1)/p)*p;
    for(uint64_t j=m-a;j<len;j+=p){ uint64_t v=rem[j]/p;uint32_t e=1; while(v%p==0){v/=p;e++;} rem[j]=v; tau[j]*=(e+1);} }
  for(uint32_t i=0;i<len;i++) if(rem[i]>1) tau[i]*=2;
}
static uint32_t g(uint32_t a,uint32_t b){while(b){uint32_t t=a%b;a=b;b=t;}return a;}
static int td(uint32_t n){int t=0;for(uint32_t d=1;(uint64_t)d*d<=n;d++) if(n%d==0){t++; if(d!=n/d)t++;} return t;}
int main(int argc,char**argv){
  omp_set_num_threads(2); mkprimes();
  if(argc>1){ // validate on [1,2e6] with small segments
    uint32_t L=100003; uint64_t*rem=malloc(8*L); uint16_t*tau=malloc(2*L); long bad=0,tot=0;
    for(uint64_t a=1;a<=2000000;a+=L){ uint32_t len=(a+L-1>2000000)?(uint32_t)(2000000-a+1):L; seg(a,len,rem,tau);
      for(uint32_t i=0;i<len;i++){tot++; if(tau[i]!=td((uint32_t)(a+i))) bad++;} }
    printf("validate [1,2000000]: checked %ld, mismatches %ld\n",tot,bad); return bad!=0; }
  uint64_t best[2][21][21]; // per-thread
  for(int t=0;t<2;t++)for(int i=0;i<21;i++)for(int j=0;j<21;j++)best[t][i][j]=0;
  static uint32_t T0[21][21],T1[21][21];
  uint64_t nseg=(LIM+SEG-1)/SEG; // n in [1,LIM]; need tau up to LIM+1
  #pragma omp parallel
  { int th=omp_get_thread_num(); uint64_t*rem=malloc(8*(SEG+1)); uint16_t*tau=malloc(2*(SEG+1));
    #pragma omp for schedule(dynamic,4)
    for(uint64_t s=0;s<nseg;s++){ uint64_t a=1+s*SEG; uint32_t cnt=SEG; if(a+cnt-1>LIM)cnt=LIM-a+1;
      seg(a,cnt+1,rem,tau);
      for(uint32_t i=0;i<cnt;i++){ uint32_t x=tau[i],y=tau[i+1]; uint32_t d=g(x,y); uint32_t p=y/d,q=x/d;
        if(p<=20&&q<=20){ uint64_t n=a+i; if(!best[th][p][q]||n<best[th][p][q]){best[th][p][q]=n;T0[p][q]=0;} } }
    } }
  // merge, then recompute taus for the answers
  uint64_t*rem=malloc(8*8);uint16_t*tau=malloc(2*8);
  for(int p=1;p<=20;p++)for(int q=1;q<=20;q++){ if(g(p,q)!=1)continue; uint64_t n=0;
    for(int t=0;t<2;t++) if(best[t][p][q]&&(!n||best[t][p][q]<n)) n=best[t][p][q];
    if(!n){printf("%d,%d,none\n",p,q);continue;}
    seg(n,2,rem,tau); if((uint64_t)q*tau[1]!=(uint64_t)p*tau[0]) {printf("INCONSISTENT\n");}
    printf("%d,%d,%llu,%d,%d\n",p,q,(unsigned long long)n,tau[0],tau[1]); }
  return 0; }
