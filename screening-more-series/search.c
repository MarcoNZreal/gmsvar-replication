/* Exact BIC search over SVAR graphs, with and without a screen.
   Window: k current variables (0..k-1) then k*p lagged variables.
   C is the window covariance matrix with divisor N (intercepts removed).
   Every method uses the same branch-and-bound search, so times are comparable. */
#include <R.h>
#include <Rinternals.h>
#include <math.h>
#include <string.h>
#include <time.h>
#define MQ 48

static int k, q; static double N, logN;   /* logN: penalty per link */ static const double *C;
static double nodes;                     /* regressions evaluated in the search */
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }

/* regress i on set v[0..m-1]: inverse, coefficients, residual variance */
static double fit(int i, const int *v, int m, double *inv, double *b){
  double A[MQ*MQ];
  for(int r=0;r<m;r++) for(int c=0;c<m;c++) A[r*m+c]=C[v[r]+q*v[c]];
  for(int j=0;j<m;j++){                 /* Gauss-Jordan; A is positive definite */
    double d=1/A[j*m+j]; A[j*m+j]=1;
    for(int c=0;c<m;c++) A[j*m+c]*=d;
    for(int r=0;r<m;r++) if(r!=j){ double f=A[r*m+j]; A[r*m+j]=0;
      for(int c=0;c<m;c++) A[r*m+c]-=f*A[j*m+c]; }
  }
  double s=C[i+q*i];
  for(int r=0;r<m;r++){ b[r]=0; for(int c=0;c<m;c++) b[r]+=A[r*m+c]*C[v[c]+q*i]; s-=b[r]*C[v[r]+q*i]; }
  memcpy(inv,A,sizeof(double)*m*m);
  return s;
}

/* Best subset of the undecided lags. Node: nf links are forced, u[0..m-1] are
   undecided and all in the model; rss, inv, b describe that regression
   restricted to the undecided variables. */
static double best; static int bestset[MQ], nbest, forced[MQ];
static void bb(int nf0,int nl,const int *u,int m,const double *inv,const double *b,double rss){
  double f=N*log(rss);
  double here=f+logN*(nf0+nl+m);
  if(here<best){ best=here; nbest=0; for(int r=0;r<nl;r++) bestset[nbest++]=forced[r]; for(int r=0;r<m;r++) bestset[nbest++]=u[r]; }
  if(!m || f+logN*(nf0+nl)>=best) return;
  int w=0; double dm=-1;
  for(int r=0;r<m;r++){ double d=b[r]*b[r]/inv[r*m+r]; if(d>dm){dm=d;w=r;} }
  int v[MQ]; double I2[MQ*MQ], b2[MQ]; int n=m-1;
  /* force the strongest undecided lag */
  for(int r=0,a=0;r<m;r++) if(r!=w){ v[a]=u[r]; b2[a]=b[r]; for(int c=0,e=0;c<m;c++) if(c!=w) I2[a*n+e++]=inv[r*m+c]; a++; }
  forced[nl]=u[w];
  bb(nf0,nl+1,v,n,I2,b2,rss);
  /* delete it */
  double r2=rss+dm; nodes++;
  if(N*log(r2)+logN*(nf0+nl)>=best) return;
  double g=1/inv[w*m+w];
  for(int r=0,a=0;r<m;r++) if(r!=w){ b2[a]=b[r]-inv[r*m+w]*b[w]*g; for(int c=0,e=0;c<m;c++) if(c!=w) I2[a*n+e++]=inv[r*m+c]-inv[r*m+w]*inv[w*m+c]*g; a++; }
  bb(nf0,nl,v,n,I2,b2,r2);
}

/* allowed: q x k. Returns minimum BIC; gr (q x k) receives the selected graph. */
static double search(const int *al,int *gr){
  int M=1<<k;
  double *sc=(double*)R_alloc(M*k,sizeof(double)), *F=(double*)R_alloc(M,sizeof(double));
  int *arg=(int*)R_alloc(M*k,sizeof(int)), *last=(int*)R_alloc(M,sizeof(int));
  double *ls=(double*)R_alloc((size_t)M*k,sizeof(double));
  int *set=(int*)R_alloc((size_t)M*k*(q-k),sizeof(int)), *ns=(int*)R_alloc(M*k,sizeof(int));
  double inv[MQ*MQ], iu[MQ*MQ], b[MQ];
  for(int i=0;i<k;i++) for(int P=0;P<M;P++){
    int id=P+M*i; sc[id]=ls[id]=R_PosInf; arg[id]=P;
    if(P>>i&1) continue;
    int v[MQ], m=0, ok=1;
    for(int j=0;j<k;j++) if(P>>j&1){ if(!al[j+q*i]) ok=0; v[m++]=j; }
    if(ok){
      int np=m; for(int j=k;j<q;j++) if(al[j+q*i]) v[m++]=j;
      double rss=fit(i,v,m,inv,b); nodes++;
      int u=m-np; for(int r=0;r<u;r++) for(int c=0;c<u;c++) iu[r*u+c]=inv[(r+np)*m+c+np];
      best=R_PosInf; bb(np,0,v+np,u,iu,b+np,rss);
      ls[id]=best; ns[id]=nbest; memcpy(set+(size_t)id*(q-k),bestset,sizeof(int)*nbest);
    }
    sc[id]=ls[id];
    for(int j=0;j<k;j++) if(P>>j&1){ int o=(P^(1<<j))+M*i; if(sc[o]<sc[id]){ sc[id]=sc[o]; arg[id]=arg[o]; } }
  }
  F[0]=0;
  for(int S=1;S<M;S++){ F[S]=R_PosInf; for(int i=0;i<k;i++) if(S>>i&1){ double x=F[S^(1<<i)]+sc[(S^(1<<i))+M*i]; if(x<F[S]){F[S]=x;last[S]=i;} } }
  memset(gr,0,sizeof(int)*q*k);
  for(int S=M-1;S;){ int i=last[S]; S^=1<<i; int id=arg[S+M*i]+M*i;
    for(int j=0;j<k;j++) if(arg[S+M*i]>>j&1) gr[j+q*i]=1;
    for(int r=0;r<ns[id];r++) gr[set[(size_t)id*(q-k)+r]+q*i]=1; }
  return F[M-1];
}

/* screens: type 1 full regressions, type 2 every subset of the other currents */
static void screen(int type,double cut,int *al){
  double inv[MQ*MQ], b[MQ]; int M=1<<k;
  memset(al,0,sizeof(int)*q*k);
  for(int i=0;i<k;i++) for(int P=0;P<M;P++){
    if(P>>i&1) continue;
    if(type==1 && P!=((M-1)^(1<<i))) continue;
    int v[MQ],m=0; for(int j=0;j<k;j++) if(P>>j&1) v[m++]=j;
    for(int j=k;j<q;j++) v[m++]=j;
    double s=fit(i,v,m,inv,b), nu=N-m-1;
    for(int r=0;r<m;r++) if(fabs(b[r])>cut*sqrt(s*inv[r*m+r]/nu)){ al[v[r]+q*i]=1; if(v[r]<k) al[i+q*v[r]]=1; }
  }
}

/* log10 of the number of acyclic graphs using only allowed pairs */
static double logcount(const int *al){
  int M=1<<k; double *a=(double*)R_alloc(M,sizeof(double)); a[0]=1;
  for(int S=1;S<M;S++){ a[S]=0; for(int T=S;T;T=(T-1)&S){ int e=0,n=0; for(int i=0;i<k;i++) if(T>>i&1){ n++; for(int j=0;j<k;j++) if((S^T)>>j&1) e+=al[j+q*i]; }
      a[S]+=(n&1?1:-1)*ldexp(a[S^T],e); } }
  int l=0; for(int i=0;i<k;i++) for(int j=k;j<q;j++) l+=al[j+q*i];
  return log10(a[M-1])+l*log10(2.);
}

static double bicof(const int *g){
  double t=0,inv[MQ*MQ],b[MQ]; for(int i=0;i<k;i++){ int v[MQ],m=0; for(int j=0;j<q;j++) if(g[j+q*i]) v[m++]=j; t+=N*log(fit(i,v,m,inv,b))+m*logN; } return t; }

/* One series: none, BIC screen, order-aware, fixed level, then none and
   order-aware with the extended BIC (gamma = 0.5), whose penalty per link is
   log N + 2 gamma log(q-1) for q-1 candidate predictors. `which` selects. */
SEXP analyse(SEXP C_,SEXP N_,SEXP k_,SEXP G_,SEXP cutf,SEXP which){
  const double ext[6]={0,0,0,0,.5,.5}; const int scr[6]={0,1,2,3,0,2};
  k=asInteger(k_); q=nrows(C_); N=asReal(N_); logN=log(N); C=REAL(C_);
  if(q>MQ) error("too many variables");
  const int *G=INTEGER(G_);
  SEXP R=PROTECT(allocMatrix(REALSXP,9,6)); double *o=REAL(R);
  int *al=(int*)R_alloc(q*k,sizeof(int)), *gr=(int*)R_alloc(q*k,sizeof(int));
  for(int h=0;h<6;h++,o+=9){ int m=scr[h];
    for(int r=0;r<9;r++) o[r]=NA_REAL;
    if(!LOGICAL(which)[h]) continue;
    double cut=sqrt(log(N)); logN=log(N)+2*ext[h]*log(q-1.);
    double bt=bicof(G);
    double t0=now();
    if(m==0) for(int i=0;i<k;i++) for(int j=0;j<q;j++) al[j+q*i]=i!=j;
    if(m==1) screen(1,cut,al);
    if(m==2) screen(2,cut,al);
    if(m==3) screen(1,asReal(cutf),al);
    double t1=now(); nodes=0;
    double v=search(al,gr), t2=now();
    int kept=0,lost=0,miss=0,extra=0;
    for(int i=0;i<k;i++) for(int j=0;j<q;j++){ if(j<k&&j>=i) continue;
      int t=G[j+q*i]||(j<k&&G[i+q*j]), s=gr[j+q*i]||(j<k&&gr[i+q*j]);
      kept+=al[j+q*i]; lost+=t&&!al[j+q*i]; miss+=t&&!s; extra+=s&&!t; }
    o[0]=!lost && fabs(v-bt)<1e-6; o[1]=!lost; o[2]=kept; o[3]=logcount(al);
    o[4]=miss; o[5]=extra; o[6]=t1-t0; o[7]=t2-t1; o[8]=nodes;
  }
  UNPROTECT(1); return R;
}

/* x[t] = sum A_l x[t-l] + e[t]; e is k x n and is overwritten */
SEXP recurse(SEXP e_,SEXP A_){
  SEXP x_=PROTECT(duplicate(e_)); int K=nrows(x_),n=ncols(x_),kp=ncols(A_); double *x=REAL(x_),*A=REAL(A_);
  for(int t=kp/K;t<n;t++) for(int i=0;i<K;i++) for(int l=0;l<kp;l++) x[i+K*t]+=A[i+K*l]*x[l%K+K*(t-1-l/K)];
  UNPROTECT(1); return x_;
}
