/* Program B (Quantavane, 12 Dec 2026), written separately from A. Exact integer check of a Collatz-Wielandt
   certificate for rho(T_{m,n}) (He, arXiv 2607.28810). SOURCE-side depth-first enumeration of every partial
   matching of the layer graph (source (a,b) -> targets (a,b), (a+1 mod m,b), (a,b+1 mod n)); for each matching
   with source set S and target set W adds x[complement W] to y[S] in unsigned 128-bit integers.
   Then checks 2^30 * y[S] <= P * x[S] for every S (exact).  x: file of 2^N little-endian uint64, all >= 1.
   usage: dimer3_b m n xfile P threads [dump]   (dump: print y for every S, small N only) */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <pthread.h>
typedef unsigned __int128 u128;
static int m,n,N,K; static uint64_t NS,FULL,P; static uint64_t *x; static uint64_t tgt[64][3];
static int nexttask; static pthread_mutex_t mu=PTHREAD_MUTEX_INITIALIZER;
static long double gmax=0; static uint64_t gargs=0; static long gfail=0; static int dump=0;
typedef struct { u128 *y; uint64_t pre; } ctx_t;
static void dfs(ctx_t *c,int i,uint64_t S,uint64_t W){
  if(i==N){ c->y[S>>K]+=x[FULL&~W]; return; }
  if(i<K){ if(!((c->pre>>i)&1)){ dfs(c,i+1,S,W); return; } }
  else dfs(c,i+1,S,W);
  for(int d=0;d<3;d++){ uint64_t t=tgt[i][d]; if(!(W&t)) dfs(c,i+1,S|(1ULL<<i),W|t); } }
static void *worker(void*a){ (void)a; uint64_t sz=1ULL<<(N-K); u128 *y=malloc(sz*16);
  for(;;){ pthread_mutex_lock(&mu); int tk=nexttask++; pthread_mutex_unlock(&mu); if(tk>=(1<<K)) break;
    for(uint64_t j=0;j<sz;j++) y[j]=0; ctx_t c={y,(uint64_t)tk}; dfs(&c,0,0,0);
    long double lm=0; uint64_t la=0; long lf=0;
    for(uint64_t j=0;j<sz;j++){ uint64_t S=(j<<K)|(uint64_t)tk; u128 lhs=y[j]<<30, rhs=(u128)P*x[S];
      if(lhs>rhs) lf++; long double r=(long double)y[j]/(long double)x[S]; if(r>lm){lm=r;la=S;}
      if(dump) { pthread_mutex_lock(&mu); printf("Y %llu %.0Lf\n",(unsigned long long)S,(long double)y[j]); pthread_mutex_unlock(&mu);} }
    pthread_mutex_lock(&mu); if(lm>gmax){gmax=lm;gargs=la;} gfail+=lf; pthread_mutex_unlock(&mu); }
  free(y); return NULL; }
int main(int argc,char**argv){ m=atoi(argv[1]);n=atoi(argv[2]);N=m*n;NS=1ULL<<N;FULL=NS-1;
  P=strtoull(argv[4],0,10); int th=atoi(argv[5]); dump=(argc>6); K=N>=12?6:0;
  for(int a=0;a<m;a++)for(int b=0;b<n;b++){ int s=a*n+b; tgt[s][0]=1ULL<<s; tgt[s][1]=1ULL<<(((a+1)%m)*n+b); tgt[s][2]=1ULL<<(a*n+(b+1)%n); }
  x=malloc(NS*8); FILE*f=fopen(argv[3],"rb"); if(fread(x,8,NS,f)!=NS){printf("bad x\n");return 1;} fclose(f);
  for(uint64_t S=0;S<NS;S++) if(x[S]==0){printf("x has a zero\n");return 1;}
  pthread_t t[64]; for(int i=0;i<th;i++) pthread_create(&t[i],0,worker,0); for(int i=0;i<th;i++) pthread_join(t[i],0);
  printf("RESULT B m=%d n=%d maxratio=%.15Lf at S=%llu P=%llu lambda=P/2^30=%.15Lf fails=%ld %s\n",m,n,gmax,(unsigned long long)gargs,
    (unsigned long long)P,(long double)P/1073741824.0L,gfail,gfail?"REFUSED":"HOLDS"); return 0; }
