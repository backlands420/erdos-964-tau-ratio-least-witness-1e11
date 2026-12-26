// Erdos 964: least n with tau(n+1)/tau(n) = p/q (reduced), p,q<=P (default 100), for n<=N. usage: s964 N [P]
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <omp.h>
typedef uint64_t u64; typedef uint32_t u32;
#define B (1u<<19)
#define TM 4096
static u32 *pr; static u64 *pinv,*plim; static int np;
static u64 inv64(u64 p){u64 x=p; for(int i=0;i<6;i++) x*=2-p*x; return x;}
static unsigned gcdu(unsigned a,unsigned b){while(b){unsigned t=a%b;a=b;b=t;}return a;}
int main(int argc,char**argv){
  u64 N=strtoull(argv[1],0,10); int P=argc>2?atoi(argv[2]):100; int W=P+1;
  uint16_t*red=malloc(2*TM*TM); // index p*W+q or 0xFFFF
  for(unsigned a=0;a<TM;a++)for(unsigned b=0;b<TM;b++){ if(!a||!b){red[a*TM+b]=0xFFFF;continue;} unsigned g=gcdu(a,b); unsigned p=a/g,q=b/g; red[a*TM+b]=(p<=P&&q<=P)?(uint16_t)(p*W+q):0xFFFF; }
  u64 top=N+2; u64 lim=1; while(lim*lim<top) lim++;
  char*s=calloc(lim+1,1); pr=malloc(4*(lim/2+10)); np=0;
  for(u64 i=2;i<=lim;i++){ if(!s[i]){pr[np++]=i; for(u64 j=i*i;j<=lim;j+=i)s[j]=1;} }
  pinv=malloc(8*np); plim=malloc(8*np);
  for(int i=0;i<np;i++){ if(pr[i]==2){pinv[i]=1;plim[i]=0;} else {pinv[i]=inv64(pr[i]); plim[i]=UINT64_MAX/pr[i];} }
  u64 nb=(N+B-1)/B; int nt=omp_get_max_threads(); int NI=W*W;
  u64*mn=malloc(8*(size_t)nt*NI); memset(mn,0,8*(size_t)nt*NI); u32*ta=calloc((size_t)nt*NI,4),*tb=calloc((size_t)nt*NI,4);
  #pragma omp parallel
  { int t=omp_get_thread_num(); u64*rem=malloc(8*(B+1)); u32*tau=malloc(4*(B+1)); u64*m=mn+(size_t)t*NI; u32*xa=ta+(size_t)t*NI,*xb=tb+(size_t)t*NI;
    #pragma omp for schedule(dynamic,4)
    for(u64 k=0;k<nb;k++){ u64 a=1+k*B; u64 e=a+B; if(e>N+1)e=N+1; u32 len=e-a+1; // integers a..e inclusive (n in [a,e-1], pairs (n,n+1))
      for(u32 i=0;i<len;i++){rem[i]=a+i;tau[i]=1;}
      for(int pi=0;pi<np;pi++){ u64 p=pr[pi]; if(p*p>a+len) break; u64 mm=(a+p-1)/p*p; u32 j=mm-a;
        if(p==2){ for(;j<len;j+=2){ u64 x=rem[j]; int c=__builtin_ctzll(x); rem[j]=x>>c; tau[j]*=c+1; } }
        else { u64 iv=pinv[pi],L=plim[pi]; for(;j<len;j+=p){ u64 x=rem[j]; u32 c=0; for(;;){ u64 q=x*iv; if(q>L)break; x=q;c++; } rem[j]=x; tau[j]*=c+1; } } }
      for(u32 i=0;i<len;i++) if(rem[i]>1) tau[i]*=2;
      for(u32 i=0;i+1<len;i++){ u32 x=tau[i+1],y=tau[i]; uint16_t r= (x<TM&&y<TM)? red[x*TM+y] : 0xFFFF;
        if(r!=0xFFFF){ u64 n=a+i; if(!m[r]||n<m[r]){m[r]=n;xa[r]=y;xb[r]=x;} } }
    }
    free(rem);free(tau); }
  // combine
  printf("# N=%llu P=%d\np,q,first_n,tau_n,tau_n_plus_1\n",(unsigned long long)N,P); int found=0,tot=0; u64 lastfirst=0;
  for(int p=1;p<=P;p++)for(int q=1;q<=P;q++){ if(gcdu(p,q)!=1)continue; tot++; int r=p*W+q; u64 best=0;u32 xa=0,xb=0;
    for(int t=0;t<nt;t++){ u64 v=mn[(size_t)t*NI+r]; if(v&&(!best||v<best)){best=v;xa=ta[(size_t)t*NI+r];xb=tb[(size_t)t*NI+r];} }
    if(best){found++; if(best>lastfirst)lastfirst=best; printf("%d,%d,%llu,%u,%u\n",p,q,(unsigned long long)best,xa,xb);} }
  fprintf(stderr,"reduced_pairs=%d found=%d last_first_n=%llu\n",tot,found,(unsigned long long)lastfirst);
  return 0;}
