// G31-A4b: P-level check in C.
// Enumerate all graded signed (r,s,<=28) colour matrices C(i,j)=a_i^b_j with A,B in Z_2^5, 0 in A, 0 in B,
// (A+B) ∩ Z = empty (Z = one of 3 GL(5,2)-orbit reps of 4-sets of nonzero vectors), signable.
// For each, enumerate every one-line extension (new column if dir=col, new row if dir=row) giving an intercalate
// matrix with <= MAXC colours, and test signability and gradedness (universal Z_2-grading injective on colours).
// usage: pext r s Ztype(R4|R3a|R3b) col|row [k/K partition of A-leaves]
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define MAXC 28
typedef struct { uint64_t w[3]; } bv;
static int r,s,dirrow; static uint32_t Zmask; static int ALLOWED[32],nallowed;
static long long nAleaf=0,nAB=0,nbad=0; static int PK=0,PKK=1;
static long long hist[64][64][64][8];
static int hb(const bv*v){ for(int t=2;t>=0;t--) if(v->w[t]) return t*64+63-__builtin_clzll(v->w[t]); return -1; }
static inline void bset(bv*v,int b){ v->w[b>>6]|=1ULL<<(b&63); }
static inline void bxor(bv*a,const bv*b){ a->w[0]^=b->w[0]; a->w[1]^=b->w[1]; a->w[2]^=b->w[2]; }
typedef struct { bv m[192]; unsigned char rhs[192]; unsigned char ok[192]; } gsys;
// add equation; return 0 if inconsistent
static int gadd(gsys*S,bv m,int b){
  for(;;){ int p=hb(&m); if(p<0) return b==0; if(!S->ok[p]){ S->m[p]=m; S->rhs[p]=b; S->ok[p]=1; return 1;} bxor(&m,&S->m[p]); b^=S->rhs[p]; }
}
// generic matrix checks
static int signable_mat(int R,int S,int M[16][17]){
  static gsys G; memset(G.ok,0,sizeof G.ok);
  for(int i=0;i<R;i++) for(int k=i+1;k<R;k++) for(int j=0;j<S;j++) for(int l=j+1;l<S;l++) if(M[i][j]==M[k][l]){
    bv m={{0,0,0}}; bset(&m,i*S+j); bset(&m,k*S+l); bset(&m,i*S+l); bset(&m,k*S+j);
    if(!gadd(&G,m,1)) return 0; }
  return 1;
}
static int graded_mat(int R,int S,int M[16][17]){
  uint32_t piv[32]; memset(piv,0,sizeof piv);
  for(int i=0;i<R;i++) for(int k=i+1;k<R;k++) for(int j=0;j<S;j++) for(int l=j+1;l<S;l++) if(M[i][j]==M[k][l]){
    uint32_t v=(1u<<i)|(1u<<k)|(1u<<(R+j))|(1u<<(R+l));
    while(v){ int p=31-__builtin_clz(v); if(!piv[p]){piv[p]=v;break;} v^=piv[p]; } }
  uint32_t rep[64]; int has[64]; memset(has,0,sizeof has);
  for(int i=0;i<R;i++) for(int j=0;j<S;j++){ int c=M[i][j]; if(!has[c]){ has[c]=1; uint32_t v=(1u<<i)|(1u<<(R+j)), o=0;
        while(v){ int p=31-__builtin_clz(v); if(piv[p]) v^=piv[p]; else { o|=1u<<p; v^=1u<<p; } } rep[c]=o; } }
  for(int c=0;c<64;c++) if(has[c]) for(int d=c+1;d<64;d++) if(has[d] && rep[c]==rep[d]) return 0;
  return 1;
}
static int intercalate_mat(int R,int S,int M[16][17]){
  for(int i=0;i<R;i++) for(int j=0;j<S;j++) for(int l=j+1;l<S;l++) if(M[i][j]==M[i][l]) return 0;
  for(int j=0;j<S;j++) for(int i=0;i<R;i++) for(int k=i+1;k<R;k++) if(M[i][j]==M[k][j]) return 0;
  for(int i=0;i<R;i++) for(int k=i+1;k<R;k++) for(int j=0;j<S;j++) for(int l=j+1;l<S;l++)
    if((M[i][j]==M[k][l])!=(M[i][l]==M[k][j])) return 0;
  return 1;
}
// extension enumeration on base matrix Mb (R x S), new column of length R
static int ER,ES; static int Mb[16][17]; static int where_[16][64]; static int x_[16]; static uint64_t used_;
static int newmax_; static uint64_t present_;
static int ext_cnt, ext_sig, ext_bad;
#define MAXX 4096
static int X_[MAXX][16]; static int Xng_[MAXX]; static int nX_;
static long long comp_tot[3], comp_sig[3], comp_ng[3], comp_withng[3]; static int TGT1,TGT2;
static void leaf(void){
  int M[16][17];
  for(int i=0;i<ER;i++){ for(int j=0;j<ES;j++) M[i][j]=Mb[i][j]; M[i][ES]=x_[i]; }
  if(!intercalate_mat(ER,ES+1,M)){ fprintf(stderr,"BUG non-intercalate ext\n"); exit(1);}
  ext_cnt++;
  int xng=0;
  if(signable_mat(ER,ES+1,M)){ ext_sig++; if(!graded_mat(ER,ES+1,M)){ ext_bad++; nbad++; xng=1;
      if(nbad<=5){ printf("NONGRADED signable extension:\n"); for(int i=0;i<ER;i++){ for(int j=0;j<=ES;j++) printf("%3d",M[i][j]); printf("\n");} fflush(stdout);} } }
  if(newmax_>2){ fprintf(stderr,"newmax>2 not supported for completions\n"); exit(6);}
  if(nX_<MAXX-1){ for(int i=0;i<ER;i++) X_[nX_][i]=x_[i]; Xng_[nX_]=xng; nX_++;
    int usesnew=0; for(int i=0;i<ER;i++) if(x_[i]>=32) usesnew=1;
    if(newmax_==2 && usesnew){ for(int i=0;i<ER;i++){ int c=x_[i]; X_[nX_][i]= c==32?33:(c==33?32:c); } Xng_[nX_]=xng; nX_++; }
  } else { fprintf(stderr,"MAXX overflow\n"); exit(3); }
}
// completions: choose k pairwise-compatible extension lines (k = TGT - ES), test final matrix
static uint64_t compat_[MAXX][MAXX/64+1];
static int pick_[8]; static int NGONLY=0;
static void comp_rec(int depth,int k,int start,int which){
  if(depth==k){
    int M[16][17]; if(ES+k>17) return;
    for(int i=0;i<ER;i++){ for(int j=0;j<ES;j++) M[i][j]=Mb[i][j]; for(int t=0;t<k;t++) M[i][ES+t]=X_[pick_[t]][i]; }
    if(!intercalate_mat(ER,ES+k,M)){ fprintf(stderr,"BUG compl\n"); exit(4);}
    comp_tot[which]++;
    if(signable_mat(ER,ES+k,M)){ comp_sig[which]++; int ng=!graded_mat(ER,ES+k,M); if(ng){ comp_ng[which]++;
        if(comp_ng[which]<=3){ printf("NONGRADED COMPLETION to %d lines:\n",ES+k); for(int i=0;i<ER;i++){ for(int j=0;j<ES+k;j++) printf("%3d",M[i][j]); printf("\n");} fflush(stdout);} } }
    return; }
  for(int t=start;t<nX_;t++){
    if(NGONLY && !Xng_[t]) continue;
    int ok=1; for(int u=0;u<depth;u++) if(!(compat_[pick_[u]][t>>6]>>(t&63)&1)){ok=0;break;}
    if(ok){ pick_[depth]=t; comp_rec(depth+1,k,t+1,which); }
  }
}
static void completions(void){
  if(nX_>=2048){ fprintf(stderr,"too many exts\n"); exit(5);}
  for(int a=0;a<nX_;a++){ for(int w=0;w<=MAXX/64;w++) compat_[a][w]=0; }
  for(int a=0;a<nX_;a++) for(int b=a+1;b<nX_;b++){
    int M[16][17]; for(int i=0;i<ER;i++){ for(int j=0;j<ES;j++) M[i][j]=Mb[i][j]; M[i][ES]=X_[a][i]; M[i][ES+1]=X_[b][i]; }
    if(ES+2<=17 && intercalate_mat(ER,ES+2,M)){ compat_[a][b>>6]|=1ULL<<(b&63); compat_[b][a>>6]|=1ULL<<(a&63); } }
  int k1=TGT1-ES, k2=TGT2-ES;
  if(NGONLY){ int c=0; for(int t=0;t<nX_;t++) c+=Xng_[t]; if(c<k1) return; }
  if(k1>=1 && k1<=8) comp_rec(0,k1,0,0);
  if(k2>=1 && k2<=8) comp_rec(0,k2,0,1);
}
static int stk[64],sp;
static int assign(int i,int c){
  int todo_i[512],todo_c[512],nt=0; todo_i[nt]=i; todo_c[nt]=c; nt++;
  while(nt){ nt--; int ii=todo_i[nt], cc=todo_c[nt];
    if(x_[ii]>=0){ if(x_[ii]!=cc) return 0; continue; }
    if(where_[ii][cc]>=0) return 0; if(used_>>cc&1) return 0;
    x_[ii]=cc; used_|=1ULL<<cc; stk[sp++]=ii;
    if(cc<32) for(int k=0;k<ER;k++) if(k!=ii){ int l=where_[k][cc]; if(l>=0){ if(nt>=512){fprintf(stderr,"overflow\n");exit(2);} todo_i[nt]=k; todo_c[nt]=Mb[ii][l]; nt++; } }
  }
  return 1;
}
static void rec(void){
  int i=-1; for(int k=0;k<ER;k++) if(x_[k]<0){i=k;break;}
  if(i<0){ leaf(); return; }
  int nused=0; for(int t=0;t<newmax_;t++) if(used_>>(32+t)&1) nused++;
  for(int c=0;c<64;c++){
    int isnew = c>=32;
    if(!isnew && !(present_>>c&1)) continue;
    if(isnew && c!=32+nused) continue;
    if(isnew && nused>=newmax_) continue;
    if(where_[i][c]>=0 || (used_>>c&1)) continue;
    int sp0=sp; uint64_t u0=used_;
    if(assign(i,c)) rec();
    while(sp>sp0){ sp--; x_[stk[sp]]=-1; } used_=u0;
  }
}
static void do_ext(int R,int S,int M[16][17]){
  ER=R; ES=S; present_=0;
  for(int i=0;i<R;i++){ for(int c=0;c<64;c++) where_[i][c]=-1; for(int j=0;j<S;j++){ Mb[i][j]=M[i][j]; where_[i][M[i][j]]=j; present_|=1ULL<<M[i][j]; } x_[i]=-1; }
  newmax_=MAXC-__builtin_popcountll(present_); if(newmax_<0) newmax_=0;
  used_=0; sp=0; ext_cnt=ext_sig=ext_bad=0; nX_=0; rec(); completions();
}
// enumeration
static int A[16],B[16];
static void Bdfs(int nb,int start,int*Fl,int nF,gsys*S){
  if(nb==s){
    nAB++;
    int M[16][17]; int R,SS; uint32_t colset=0;
    for(int i=0;i<r;i++) for(int j=0;j<s;j++) colset|=1u<<(A[i]^B[j]);
    if(!dirrow){ R=r; SS=s; for(int i=0;i<r;i++) for(int j=0;j<s;j++) M[i][j]=A[i]^B[j]; }
    else { R=s; SS=r; for(int j=0;j<s;j++) for(int i=0;i<r;i++) M[j][i]=A[i]^B[j]; }
    do_ext(R,SS,M);
    int nc=__builtin_popcount(colset);
    hist[nc][ext_cnt<64?ext_cnt:63][ext_sig<64?ext_sig:63][ext_bad<8?ext_bad:7]++;
    return;
  }
  int need=s-nb;
  for(int t=start;t<=nF-need;t++){
    int b=Fl[t]; gsys S2; memcpy(&S2,S,sizeof S2); int ok=1;
    for(int bp2=0;bp2<nb && ok;bp2++){ int d=b^B[bp2];
      for(int ia=0;ia<r && ok;ia++){ int a2=A[ia]^d; int ja=-1; for(int q=0;q<r;q++) if(A[q]==a2){ja=q;break;}
        if(ja>ia){ bv m={{0,0,0}}; bset(&m,nb*r+ia); bset(&m,bp2*r+ja); bset(&m,bp2*r+ia); bset(&m,nb*r+ja);
          if(!gadd(&S2,m,1)) ok=0; } } }
    if(ok){ B[nb]=b; Bdfs(nb+1,t+1,Fl,nF,&S2); }
  }
}
static uint32_t transl(uint32_t m,int t){ uint32_t o=0; for(int e=0;e<32;e++) if(m>>e&1) o|=1u<<(e^t); return o; }
static void Adfs(int na,int start,uint32_t U){
  if(__builtin_popcount(U)>32-s) return;
  if(na==r){
    nAleaf++; if((nAleaf%PKK)!=PK) return;
    int Fl[32],nF=0; for(int y=1;y<32;y++) if(!(U>>y&1)) Fl[nF++]=y;
    static gsys S0; memset(S0.ok,0,sizeof S0.ok); B[0]=0;
    Bdfs(1,0,Fl,nF,&S0); return;
  }
  for(int t=start;t<nallowed;t++){ A[na]=ALLOWED[t]; Adfs(na+1,t+1,U|transl(Zmask,ALLOWED[t])); }
}
int main(int argc,char**argv){
  r=atoi(argv[1]); s=atoi(argv[2]); const char*zt=argv[3]; dirrow=!strcmp(argv[4],"row");
  if(argc>5) sscanf(argv[5],"%d/%d",&PK,&PKK);
  TGT1=dirrow?10:16; TGT2=dirrow?0:17; if(argc>6){TGT1=atoi(argv[6]);} if(argc>7){TGT2=atoi(argv[7]);} if(argc>8) NGONLY=atoi(argv[8]);
  int Z[4]; if(!strcmp(zt,"R4")){int z[4]={1,2,4,8};memcpy(Z,z,sizeof Z);} else if(!strcmp(zt,"R3a")){int z[4]={1,2,4,3};memcpy(Z,z,sizeof Z);} else {int z[4]={1,2,4,7};memcpy(Z,z,sizeof Z);}
  Zmask=0; for(int t=0;t<4;t++) Zmask|=1u<<Z[t];
  for(int x=1;x<32;x++) if(!(Zmask>>x&1)) ALLOWED[nallowed++]=x;
  A[0]=0; Adfs(1,0,Zmask);
  printf("r %d s %d %s %s part %d/%d: A-leaves %lld, graded signable (A,B) %lld, NONGRADED signable ext %lld\n",r,s,zt,argv[4],PK,PKK,nAleaf,nAB,nbad);
  printf("completions to %d lines: total %lld signable %lld NONGRADED %lld\n",TGT1,comp_tot[0],comp_sig[0],comp_ng[0]);
  printf("completions to %d lines: total %lld signable %lld NONGRADED %lld\n",TGT2,comp_tot[1],comp_sig[1],comp_ng[1]);
  printf("hist (ncol,#ext,#signable ext,#nongraded signable ext):count\n");
  for(int a=0;a<64;a++)for(int b=0;b<64;b++)for(int c=0;c<64;c++)for(int d=0;d<8;d++) if(hist[a][b][c][d]) printf("  (%d,%d,%d,%d):%lld\n",a,b,c,d,hist[a][b][c][d]);
  return 0;
}
