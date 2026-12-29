/* Null calibration of the shift detector: simulate Brownian motion on a tree and run the whole iterative detection on every simulation. */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
/* BM message passing with leave-out branch contrasts. nodes in postorder (children before parent), root last */
void bm(int N,const int*par,const double*len,const double*x,const uint8_t*isT,const uint8_t*cut,double nug,
        double*mu,double*vd,double*mup,double*vup,double*w1,double*w2){
 for(int i=0;i<N;i++){w1[i]=0;w2[i]=0;}
 for(int i=0;i<N;i++){ if(isT[i]){ if(x[i]==x[i]){mu[i]=x[i];vd[i]=nug;}else{mu[i]=0;vd[i]=1e300;} } else { if(w1[i]>0){mu[i]=w2[i]/w1[i];vd[i]=1/w1[i];}else{mu[i]=0;vd[i]=1e300;} }
  if(par[i]>=0&&!cut[i]&&vd[i]<1e299){double pr=1/(vd[i]+len[i]);w1[par[i]]+=pr;w2[par[i]]+=pr*mu[i];}}
 for(int i=N-1;i>=0;i--){ int p=par[i]; if(p<0){mup[i]=0;vup[i]=1e300;continue;}
  double a=w1[p],bb=w2[p]; if(!cut[i]&&vd[i]<1e299){double pr=1/(vd[i]+len[i]);a-=pr;bb-=pr*mu[i];}
  if(par[p]>=0&&!cut[p]&&vup[p]<1e299){double pr=1/(vup[p]+len[p]);a+=pr;bb+=pr*mup[p];}
  if(a>1e-12){mup[i]=bb/a;vup[i]=1/a;}else{mup[i]=0;vup[i]=1e300;}}
}

static int cmpd(const void*a,const void*b){double x=*(double*)a,y=*(double*)b;return (x>y)-(x<y);}
typedef struct{double*mu,*vd,*mup,*vup,*w1,*w2,*z,*dl,*a,*mc,*a2,*m2,*m3,*s;uint8_t*keep,*hc,*pick;int*w;}WS;
static __thread int LG=0;void setlg(int v){LG=v;}
static WS mk(int n){WS q;double**p=(double**)&q;for(int i=0;i<14;i++)p[i]=malloc(sizeof(double)*n);q.keep=malloc(n);q.hc=malloc(n);q.pick=malloc(n);q.w=malloc(sizeof(int)*n);return q;}
static void fr(WS*q){double**p=(double**)q;for(int i=0;i<14;i++)free(p[i]);free(q->keep);free(q->hc);free(q->pick);free(q->w);}
static void con(int n,const int*par,const double*L,const double*x,const uint8_t*T,const uint8_t*cut,double nug,WS*q){
 bm(n,par,L,x,T,cut,nug,q->mu,q->vd,q->mup,q->vup,q->w1,q->w2);
 for(int i=0;i<n;i++){double v=q->vd[i]+q->vup[i]+L[i];q->dl[i]=q->mu[i]-q->mup[i];q->z[i]=v<1e200?q->dl[i]/sqrt(v):0;}}
static void cmax(int n,const int*par,const double*v,double*m){memset(m,0,sizeof(double)*n);for(int i=0;i<n-1;i++)if(v[i]>m[par[i]])m[par[i]]=v[i];}
/* tie=0: published procedure (unrounded); tie=1: explicit rule for tied branches. Returns number of shifts. sig<=0 estimates the robust scale. */
int detect(int n,const int*par,const double*L,const double*x,const uint8_t*T,double nug,double thr,int tie,double*sigio,uint8_t*cut,double*dlo,double*zo,int*rounds){
 WS q=mk(n);memset(cut,0,n);con(n,par,L,x,T,cut,nug,&q);double sig=*sigio;
 if(!(sig>0)){int k=0;for(int i=0;i<n;i++)if(q.z[i]!=0)q.s[k++]=fabs(q.z[i]);qsort(q.s,k,sizeof(double),cmpd);sig=(k%2?q.s[k/2]:.5*(q.s[k/2-1]+q.s[k/2]))/0.6745;*sigio=sig;}
 int it;for(it=0;it<(tie?60:40);it++){ if(it)con(n,par,L,x,T,cut,nug,&q);
  for(int i=0;i<n;i++){q.a[i]=fabs(q.z[i])/sig;if(tie)q.a[i]=rint(q.a[i]*1e6)/1e6;if(cut[i])q.a[i]=0;}q.a[n-1]=0;
  cmax(n,par,q.a,q.mc);
  for(int i=0;i<n;i++){int p=par[i]<0?n-1:par[i];q.pick[i]=q.a[i]>thr&&q.a[i]>=q.mc[i]&&q.a[i]>=q.a[p]&&q.a[i]>=q.mc[p];q.a2[i]=q.pick[i]?q.a[i]:0;}
  cmax(n,par,q.a2,q.m2);cmax(n,par,q.m2,q.m3);int k=0;
  for(int i=0;i<n;i++)if(q.pick[i]){int p=par[i]<0?n-1:par[i];int g=par[p]<0?n-1:par[p];if(!(q.a[i]>=q.m3[i]&&q.a[i]>=q.a2[g]))q.pick[i]=0;}
  if(!tie){for(int i=0;i<n;i++)if(q.pick[i]){cut[i]=1;k++;}}
  else{int m=0;for(int i=0;i<n;i++)if(q.pick[i])q.w[m++]=i;
   for(int a=1;a<m;a++){int v=q.w[a],b=a-1;while(b>=0&&q.a[q.w[b]]<q.a[v]){q.w[b+1]=q.w[b];b--;}q.w[b+1]=v;}
   memset(q.keep,0,n);memset(q.hc,0,n);
   for(int a=0;a<m;a++){int i=q.w[a],j=par[i]<0?n-1:par[i],g=par[j]<0?n-1:par[j];if(!(q.keep[j]||q.keep[g]||q.hc[j]||q.hc[i])){q.keep[i]=1;q.hc[j]=1;k++;}}
   for(int i=0;i<n;i++)if(q.keep[i])cut[i]=1;}
  if(!k)break;}
 *rounds=it;
 for(int c=0;c<10;c++){con(n,par,L,x,T,cut,nug,&q);int b=0;for(int i=0;i<n;i++)if(cut[i]&&fabs(q.z[i])/sig<thr){cut[i]=2;b++;}
  if(!b)break;for(int i=0;i<n;i++)if(cut[i]==2)cut[i]=0;}
 int c=0;for(int i=0;i<n;i++){if(cut[i])c++;if(dlo)dlo[i]=LG?100/(1+exp(-q.mu[i]))-100/(1+exp(-q.mup[i])):q.dl[i];if(zo)zo[i]=q.z[i]/sig;}
 fr(&q);return c;}
static __thread uint64_t R4[4];static inline uint64_t rl(uint64_t x,int k){return(x<<k)|(x>>(64-k));}
static uint64_t nx(void){uint64_t r=rl(R4[1]*5,7)*9,t=R4[1]<<17;R4[2]^=R4[0];R4[3]^=R4[1];R4[1]^=R4[2];R4[0]^=R4[3];R4[2]^=t;R4[3]=rl(R4[3],45);return r;}
static void sd(uint64_t s){for(int i=0;i<4;i++){uint64_t z=(s+=0x9e3779b97f4a7c15ULL);z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;z=(z^(z>>27))*0x94d049bb133111ebULL;R4[i]=z^(z>>31);}}
static double u01(void){return((nx()>>11)+.5)*(1./9007199254740992.);}
static double nrm(void){static __thread int h=0;static __thread double g;if(h){h=0;return g;}double u,v,s;do{u=2*u01()-1;v=2*u01()-1;s=u*u+v*v;}while(s>=1||s==0);s=sqrt(-2*log(s)/s);g=v*s;h=1;return u*s;}
/* scale: scale of the simulated Brownian motion (0 = GC in points, 1 = logit). det: scale on which detection is run.
   Each row of out holds: robust scale, unused, lowest and highest simulated GC, then for every threshold the number of shifts,
   the number with a change of at least 10 GC points and the largest change, and the same three values for the tie rule at thr[1]. */
void nullsim(int n,const int*par,const double*L,const uint8_t*T,const uint8_t*has,double nug,double sig,double root,int scale,int det,const double*thr,int nthr,uint64_t seed,int nsim,double*out,int nc,double*ev,int maxev,int*nev){
 double*y=malloc(8*n),*x=malloc(8*n),*dl=malloc(8*n),*z=malloc(8*n),*xg=malloc(8*n);uint8_t*cut=malloc(n);int r;*nev=0;LG=det;
 for(int s=0;s<nsim;s++){sd(seed+1000003ULL*s);nrm();double*o=out+(size_t)s*nc;y[n-1]=root;for(int i=n-2;i>=0;i--)y[i]=y[par[i]]+nrm()*sig*sqrt(L[i]);
  double mn=1e9,mx=-1e9;
  for(int i=0;i<n;i++){x[i]=NAN;if(T[i]&&has[i]){double v=y[i]+nrm()*sig*sqrt(nug);double g=scale?100/(1+exp(-v)):v;if(g<mn)mn=g;if(g>mx)mx=g;x[i]=det==scale?v:(det?log(g/(100-g)):g);}}
  double sg=0;
  for(int h=0;h<=nthr;h++){int tie=h==nthr;double t=tie?thr[1]:thr[h];int c=detect(n,par,L,x,T,nug,t,tie,&sg,cut,dl,z,&r);int big=0;double m=0;
   if(c)for(int i=0;i<n;i++)if(cut[i]){double d=dl[i];
     if(fabs(d)>m)m=fabs(d);if(fabs(d)>=10)big++;if(!tie&&h==1&&*nev<maxev){double*e=ev+3*(*nev)++;e[0]=s;e[1]=i;e[2]=dl[i];}}
   o[4+3*h]=c;o[5+3*h]=big;o[6+3*h]=m;}
  o[0]=sg;o[1]=0;o[2]=mn;o[3]=mx;}
 free(y);free(x);free(dl);free(z);free(xg);free(cut);}
