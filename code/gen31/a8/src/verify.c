// Independent 0-1 principle verifier: reads "n m" then m comparator pairs "i j" (0<=i<j<n, min->i)
// checks ALL 2^n binary inputs are sorted (bit-sliced, 256-bit vectors), reports depth (ASAP) and size.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef uint64_t v4 __attribute__((vector_size(32)));
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r"); int n,m; if(fscanf(f,"%d %d",&n,&m)!=2) return 2;
  int *A=malloc(sizeof(int)*m),*B=malloc(sizeof(int)*m); int lvl[64]={0},depth=0;
  for(int k=0;k<m;k++){ if(fscanf(f,"%d %d",&A[k],&B[k])!=2) return 2;
    if(!(0<=A[k]&&A[k]<B[k]&&B[k]<n)){printf("bad comparator %d %d\n",A[k],B[k]);return 3;}
    int l=(lvl[A[k]]>lvl[B[k]]?lvl[A[k]]:lvl[B[k]])+1; lvl[A[k]]=lvl[B[k]]=l; if(l>depth)depth=l; }
  // lanes: 256 bits -> channels 0..7 vary inside vector
  v4 base[8];
  for(int c=0;c<8;c++){ for(int w=0;w<4;w++){ uint64_t x=0; for(int b=0;b<64;b++){ int idx=w*64+b; if((idx>>c)&1) x|=1ULL<<b;} base[c][w]=x; } }
  int lo = n<8?n:8;
  uint64_t nblocks = n>8 ? (1ULL<<(n-8)) : 1;
  uint64_t bad=0;
  v4 v[64];
  v4 ones={~0ULL,~0ULL,~0ULL,~0ULL}, zero={0,0,0,0};
  v4 lanemask=ones;
  if(n<8){ // only first 2^n lanes valid
    int valid=1<<n; for(int w=0;w<4;w++){uint64_t x=0; for(int b=0;b<64;b++) if(w*64+b<valid) x|=1ULL<<b; lanemask[w]=x;}
  }
  for(uint64_t blk=0;blk<nblocks;blk++){
    for(int c=0;c<lo;c++) v[c]=base[c];
    for(int c=8;c<n;c++) v[c]= ((blk>>(c-8))&1)?ones:zero;
    for(int k=0;k<m;k++){ v4 a=v[A[k]],b=v[B[k]]; v[A[k]]=a&b; v[B[k]]=a|b; }
    v4 e=zero; for(int c=0;c+1<n;c++) e|= v[c]&~v[c+1];
    e&=lanemask;
    if(e[0]|e[1]|e[2]|e[3]){ bad++; if(bad<3) printf("unsorted input in block %llu\n",(unsigned long long)blk); }
  }
  printf("n=%d size=%d depth=%d inputs=2^%d unsorted_blocks=%llu => %s\n",n,m,depth,n,(unsigned long long)bad,bad?"NOT SORTING":"SORTING NETWORK");
  return bad?1:0;
}
