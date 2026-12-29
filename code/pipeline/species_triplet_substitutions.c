/* Assigns substitutions at fourfold-degenerate sites in triplets of species by parsimony (trio). Compile: gcc -O3 -shared -fPIC -o species_triplet_substitutions.so species_triplet_substitutions.c */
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

/* trios: A,B,O genome ids. out: spec[t][4][4] ancestral->derived, inv[t][4]; div counts */
long trio(const char*b,long L,int N,int nt,const int*tr,int32_t*spec,int32_t*inv,int32_t*dv,int64_t*off,int32_t*len){
 int m[256];for(int i=0;i<256;i++)m[i]=-1;m['A']=m['a']=0;m['C']=m['c']=1;m['G']=m['g']=2;m['T']=m['t']=3;
 int four[16]={0};four[1]=four[7]=four[5]=four[6]=four[11]=four[9]=four[10]=four[13]=1;
 for(int i=0;i<N;i++)len[i]=0; long p=0;
 while(p<L){ if(b[p]!='>'){p++;continue;} long q=p+1;while(q<L&&b[q]!='\n'&&b[q]!=' ')q++; int id=look(b+p+1,q-p-1);while(q<L&&b[q]!='\n')q++;q++;
  long s=q; while(q<L&&b[q]!='\n')q++; if(id>=0){off[id]=s;len[id]=q-s;} while(q<L&&b[q]!='>')q++; p=q;}
 long used=0;
 for(int t=0;t<nt;t++){int A=tr[3*t],B=tr[3*t+1],O=tr[3*t+2]; if(!len[A]||len[A]!=len[B]||len[A]!=len[O]||len[A]%3)continue;
  const char*a=b+off[A],*c=b+off[B],*o=b+off[O];int nc=len[A]/3; int same=0,tot=0;int32_t sp[16]={0},iv[4]={0},d[3]={0};
  for(int k=1;k<nc-1;k++){int a1=m[(unsigned char)a[3*k]],a2=m[(unsigned char)a[3*k+1]],a3=m[(unsigned char)a[3*k+2]];int c1=m[(unsigned char)c[3*k]],c2=m[(unsigned char)c[3*k+1]],c3=m[(unsigned char)c[3*k+2]];int o1=m[(unsigned char)o[3*k]],o2=m[(unsigned char)o[3*k+1]],o3=m[(unsigned char)o[3*k+2]];
   if((a1|a2|a3|c1|c2|c3|o1|o2|o3)<0)continue; tot++; if(!(a1==c1&&a1==o1&&a2==c2&&a2==o2))continue; same++; if(!four[a1*4+a2])continue;
   d[0]++; if(a3!=c3)d[1]++; if(a3!=o3)d[2]++;
   if(a3==c3){ if(a3==o3)iv[a3]++; } else if(o3==a3) sp[a3*4+c3]++; else if(o3==c3) sp[c3*4+a3]++; }
  if(tot<30||same<0.80*tot)continue; used++;
  for(int k=0;k<16;k++)spec[16*t+k]+=sp[k];for(int k=0;k<4;k++)inv[4*t+k]+=iv[k];for(int k=0;k<3;k++)dv[3*t+k]+=d[k];}
 return used;}
