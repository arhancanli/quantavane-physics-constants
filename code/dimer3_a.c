/* Program A (Quantavane, 12 Dec 2026). Upper bound on the Z^3 dimer constant l_3 via the diagonal-layer
   transfer matrix of Q. He, arXiv 2607.28810 (Thm: l_3 <= (1/mn) log rho(T_{m,n}), m,n >= 2).
   T(S,U) = number of bijections S -> complement(U), where source s=(a,b) of layer Z/m x Z/n may go to
   target (a,b), (a+1,b) or (a,b+1) (mod m, n).  y = T x is computed by a TARGET sweep with an in-place mask
   (positions < q hold "source used" bits, positions >= q hold "target in W" bits), one extra bit for the
   row wrap, and an outer loop over the n-bit pattern of row-0 targets matched across the column wrap.
   Power iteration on (T + r I) per sector pair {k, N-k}; writes x and the Collatz-Wielandt max ratio.
   usage: dimer3_a m n iters threads outfile [xin_double_file]      (orbit trick in the iteration)
          dimer3_a m n check threads xin_uint64_file Pnum           (full 2^n patterns, exact-ish check)   */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <pthread.h>
static int m,n,N; static uint64_t NS;
static double *X,*Z,*Y; static pthread_mutex_t mu=PTHREAD_MUTEX_INITIALIZER;
static int reps[64],lens[64],nreps,nextrep; 
static uint64_t rotS(uint64_t S,int v){ uint64_t r=0,rm=(1ULL<<n)-1; for(int a=0;a<m;a++){uint64_t w=(S>>(a*n))&rm;
  w=((w<<v)|(w>>(n-v)))&rm; if(v==0) w=(S>>(a*n))&rm; r|=w<<(a*n);} return r; }
static void sweep(int c,double *cur,double *nxt){
  uint64_t W2=NS<<1,Ebit=NS; memset(cur,0,W2*8); memcpy(cur,Z,NS*8);
  for(int q=0;q<N;q++){ int a=q/n,b=q%n,cb=(c>>b)&1; uint64_t bq=1ULL<<q; memset(nxt,0,W2*8);
    for(uint64_t st=0;st<W2;st++){ double v=cur[st]; if(v==0.0) continue;
      int tau=(st>>q)&1,E=(st>>N)&1,pre=0; uint64_t base=st&~bq;
      if(b==n-1){pre=E; base&=~Ebit;}
      if(a==m-1&&cb){ if(pre) continue; pre=1; }
      uint64_t pb=pre?bq:0;
      if(!tau){ if(a==0&&cb) continue; nxt[base|pb]+=v; }
      else{ if(a==0&&cb){ nxt[base|pb]+=v; continue; }
        if(!pre) nxt[base|bq]+=v;
        if(a>=1){ uint64_t p=bq>>n; if(!(st&p)) nxt[base|p|pb]+=v; }
        if(b>=1){ uint64_t p=bq>>1; if(!(st&p)) nxt[base|p|pb]+=v; } else nxt[base|Ebit|pb]+=v; } }
    double *t=cur;cur=nxt;nxt=t; }
  if(N%2==1){ /* after odd number of swaps result is in the other buffer: copy back */ }
}
static void *worker(void *arg){ (void)arg; double *c1=malloc((NS<<1)*8),*c2=malloc((NS<<1)*8);
  if(!c1||!c2){fprintf(stderr,"oom\n");exit(1);}
  for(;;){ pthread_mutex_lock(&mu); int r=nextrep++; pthread_mutex_unlock(&mu); if(r>=nreps) break;
    sweep(reps[r],c1,c2); double *res=(N%2==0)?c1:c2;
    pthread_mutex_lock(&mu);
    for(int v=0;v<lens[r];v++) for(uint64_t S=0;S<NS;S++) if(res[S]!=0.0) Y[rotS(S,v)]+=res[S];
    pthread_mutex_unlock(&mu); }
  free(c1);free(c2); return NULL; }
static void matvec(int threads,int orbits){ uint64_t full=NS-1; for(uint64_t w=0;w<NS;w++) Z[w]=X[full&~w];
  memset(Y,0,NS*8); nreps=0; nextrep=0;
  for(int c=0;c<(1<<n);c++){ if(!orbits){reps[nreps]=c;lens[nreps++]=1;continue;}
    int isrep=1,len=n; for(int v=1;v<n;v++){ int cv=((c<<v)|(c>>(n-v)))&((1<<n)-1); if(cv<c){isrep=0;break;} if(cv==c&&v<len) len=v; }
    if(isrep){reps[nreps]=c;lens[nreps++]=len;} }
  pthread_t th[64]; for(int i=0;i<threads;i++) pthread_create(&th[i],NULL,worker,NULL);
  for(int i=0;i<threads;i++) pthread_join(th[i],NULL); }
int main(int argc,char**argv){ m=atoi(argv[1]);n=atoi(argv[2]);N=m*n;NS=1ULL<<N; int threads=atoi(argv[4]);
  X=malloc(NS*8);Z=malloc(NS*8);Y=malloc(NS*8);
  if(!strcmp(argv[3],"check")){ FILE*f=fopen(argv[5],"rb"); uint64_t *xi=malloc(NS*8); if(fread(xi,8,NS,f)!=NS){printf("bad file\n");return 1;} fclose(f);
    for(uint64_t S=0;S<NS;S++) X[S]=(double)xi[S];
    matvec(threads,0); double Q=1073741824.0, P=atof(argv[6]); long double mx=0; uint64_t arg=0; long fails=0;
    for(uint64_t S=0;S<NS;S++){ long double r=(long double)Y[S]/X[S]; if(r>mx){mx=r;arg=S;}
      if((long double)Y[S]*(1.0L+1e-12L)*Q > (long double)P*X[S]) fails++; }
    printf("RESULT A-check m=%d n=%d maxratio=%.15Lf at S=%llu lambda=P/2^30=%.15f fails=%ld %s\n",m,n,mx,(unsigned long long)arg,P/Q,fails,fails?"REFUSED":"HOLDS");
    return 0; }
  int iters=atoi(argv[3]);
  if(argc>6){FILE*f=fopen(argv[6],"rb"); if(fread(X,8,NS,f)!=NS){printf("bad xin\n");return 1;} fclose(f);} else for(uint64_t S=0;S<NS;S++) X[S]=1.0;
  int nb=N/2+1; double rmax[64],rmin[64],mxb[64];
  for(int it=1;it<=iters;it++){ matvec(threads,1);
    for(int i=0;i<nb;i++){rmax[i]=0;rmin[i]=1e300;mxb[i]=0;}
    for(uint64_t S=0;S<NS;S++){ int k=__builtin_popcountll(S); if(k>N-k)k=N-k; double r=Y[S]/X[S]; if(r>rmax[k])rmax[k]=r; if(r<rmin[k])rmin[k]=r; }
    double g=0; int gk=0; for(int i=0;i<nb;i++) if(rmax[i]>g){g=rmax[i];gk=i;}
    for(uint64_t S=0;S<NS;S++){ int k=__builtin_popcountll(S); if(k>N-k)k=N-k; X[S]=Y[S]+rmax[k]*X[S]; if(X[S]>mxb[k])mxb[k]=X[S]; }
    for(uint64_t S=0;S<NS;S++){ int k=__builtin_popcountll(S); if(k>N-k)k=N-k; X[S]/=mxb[k]; if(X[S]<1e-280)X[S]=1e-280; }
    { char tmp[1024]; snprintf(tmp,sizeof tmp,"%s.tmp",argv[5]); FILE*cf=fopen(tmp,"wb"); fwrite(X,8,NS,cf); fclose(cf); rename(tmp,argv[5]); }
    printf("it %d top sector %d/%d: maxratio %.12f minratio %.12f bound %.9f\n",it,gk,N-gk,g,rmin[gk],log(g)/N); fflush(stdout); }
  FILE*f=fopen(argv[5],"wb"); fwrite(X,8,NS,f); fclose(f); return 0; }
