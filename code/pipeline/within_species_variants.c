/* Counts single-genome, rare and common variants at fourfold-degenerate sites within species (poly). Compile: gcc -O3 -shared -fPIC -o within_species_variants.so within_species_variants.c */
#include <stdint.h>
#include <string.h>
#include <stdlib.h>
static uint32_t *H=0; static uint32_t HS=0; static const char*ACC; static int AL; 
static uint64_t hh(const char*s,int n){uint64_t h=1469598103934665603ULL;for(int i=0;i<n;i++){h^=(unsigned char)s[i];h*=1099511628211ULL;}return h^(h>>29);}
static int alen(const char*s){int n=0;while(n<AL&&s[n])n++;return n;}
void init(const char*acc,int n,int al){ACC=acc;AL=al;HS=1;while(HS<(uint32_t)n*4)HS<<=1;free(H);H=calloc(HS,4);
 for(int i=0;i<n;i++){const char*s=acc+(size_t)i*al;uint32_t k=hh(s,alen(s))&(HS-1);while(H[k])k=(k+1)&(HS-1);H[k]=i+1;}}
static int look(const char*s,int n){uint32_t k=hh(s,n)&(HS-1);while(H[k]){const char*a=ACC+(size_t)(H[k]-1)*AL;if(alen(a)==n&&!memcmp(a,s,n))return H[k]-1;k=(k+1)&(HS-1);}return -1;}
/* codon index: A0 C1 G2 T3 */
long parse(const char*b,long L,int32_t*cod,uint16_t*g4gc,uint16_t*g4n,int gene,int G,long*miss){
 int m[256];for(int i=0;i<256;i++)m[i]=-1;m['A']=m['a']=0;m['C']=m['c']=1;m['G']=m['g']=2;m['T']=m['t']=3;
 int four[16]={0};/*AC,CT,CC,CG,GT,GC,GG,TC*/ four[1]=four[7]=four[5]=four[6]=four[11]=four[9]=four[10]=four[13]=1;
 long p=0,nr=0;*miss=0;
 while(p<L){ if(b[p]!='>'){p++;continue;} long q=p+1;while(q<L&&b[q]!='\n'&&b[q]!=' ')q++; int id=look(b+p+1,q-p-1);while(q<L&&b[q]!='\n')q++;q++;
  int c[3],k=0,first=1;long gc=0,n=0;
  while(q<L&&b[q]!='>'){ if(b[q]>' '){c[k++]=m[(unsigned char)b[q]]; if(k==3){k=0; if(first){first=0;} else if(id>=0&&c[0]>=0&&c[1]>=0&&c[2]>=0){int d=c[0]*4+c[1];cod[(size_t)id*64+d*4+c[2]]++; if(four[d]){n++;gc+=(c[2]==1||c[2]==2);}}}} q++;}
  if(id<0)(*miss)++; else {g4gc[(size_t)id*G+gene]=gc;g4n[(size_t)id*G+gene]=n;nr++;}
  p=q;}
 return nr;}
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

/* polymorphism within species. sp start pointers into mem[] (genome ids). out per species: cls 0 singleton,1 rare(2..10%),2 common(>10%), each 4x4 major->minor; inv[4]; stats */
long poly(const char*b,long L,int N,int ns,const int*st,const int*mem,int32_t*out,int32_t*inv,int32_t*used,int64_t*off,int32_t*len,int maxsing){
 int m[256];for(int i=0;i<256;i++)m[i]=-1;m['A']=m['a']=0;m['C']=m['c']=1;m['G']=m['g']=2;m['T']=m['t']=3;
 int four[16]={0};four[1]=four[7]=four[5]=four[6]=four[11]=four[9]=four[10]=four[13]=1;
 for(int i=0;i<N;i++)len[i]=0; long p=0;
 while(p<L){ if(b[p]!='>'){p++;continue;} long q=p+1;while(q<L&&b[q]!='\n'&&b[q]!=' ')q++; int id=look(b+p+1,q-p-1);while(q<L&&b[q]!='\n')q++;q++;
  long s=q; while(q<L&&b[q]!='\n')q++; if(id>=0){off[id]=s;len[id]=q-s;} while(q<L&&b[q]!='>')q++; p=q;}
 long tot=0; int*ids=malloc(sizeof(int)*100000); int*sc=malloc(sizeof(int)*100000); int*ev=malloc(sizeof(int)*200000);
 for(int s=0;s<ns;s++){ int n0=st[s+1]-st[s]; const int*g=mem+st[s]; int best=0,bl=0;
  for(int i=0;i<n0;i++){int l=len[g[i]]; if(!l||l%3)continue; int c=0;for(int j=0;j<n0;j++)c+=len[g[j]]==l; if(c>best){best=c;bl=l;} if(best*2>n0)break;}
  if(best<8)continue; int n=0;for(int i=0;i<n0;i++)if(len[g[i]]==bl)ids[n++]=g[i]; for(int i=0;i<n;i++)sc[i]=0;
  int nc=bl/3,ne=0; tot++; used[2*s]++; used[2*s+1]+=n;
  for(int k=1;k<nc-1;k++){ const char*r=b+off[ids[0]]+3*k; int a1=m[(unsigned char)r[0]],a2=m[(unsigned char)r[1]]; if(a1<0||a2<0||!four[a1*4+a2])continue;
   int c[4]={0},okk=1,l1=-1; for(int i=0;i<n;i++){const char*x=b+off[ids[i]]+3*k;int x3=m[(unsigned char)x[2]]; if(m[(unsigned char)x[0]]!=a1||m[(unsigned char)x[1]]!=a2||x3<0){okk=0;break;} c[x3]++;}
   if(!okk)continue; int M=0;for(int j=1;j<4;j++)if(c[j]>c[M])M=j; int nal=0,mi=-1;for(int j=0;j<4;j++)if(j!=M&&c[j]){nal++;mi=j;}
   if(nal==0){inv[4*s+M]++;continue;} if(nal>1)continue;
   if(c[mi]==1){ for(int i=0;i<n;i++)if(m[(unsigned char)b[off[ids[i]]+3*k+2]]==mi){l1=i;break;} sc[l1]++; if(ne<100000){ev[2*ne]=l1;ev[2*ne+1]=M*4+mi;ne++;} }
   else out[48*s+(c[mi]*10<=n?16:32)+M*4+mi]++; }
  for(int e=0;e<ne;e++) if(sc[ev[2*e]]<=maxsing) out[48*s+ev[2*e+1]]++; }
 free(ids);free(sc);free(ev); return tot;}
