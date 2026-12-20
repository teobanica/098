/* Claude's independent enumeration of the probabilities in Section 4.
   This edition removes an unused 64-bit shift, adds exact checks and
   precomputes the 27 masks for triples of entries in {-1,0,1}.
   Compile with cc -std=c11 -O3 orders.c -o orders and run ./orders. */
#include <assert.h>
#ifdef NDEBUG
#error Run with assertions enabled
#endif
// Independent recomputation: order-8 forced counts for 6 visiting orders, pair and triple tests.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 8
static int M[200000][N][N]; static int cnt=0;
static int cur[N][N];
static void gen(int r){
  if(r==N){ memcpy(M[cnt++],cur,sizeof cur); return; }
  for(int x=0;x<(1<<(N-1));x++){
    int v[N]; v[0]=1; for(int j=1;j<N;j++) v[j]=(x>>(j-1))&1?-1:1;
    int ok=1; for(int k=0;k<r&&ok;k++){int s=0; for(int j=0;j<N;j++) s+=v[j]*cur[k][j]; if(s) ok=0;}
    if(ok){ memcpy(cur[r],v,sizeof v); gen(r+1);} }
}
// board: 0 unknown, +-1 known
static int B[N][N];
static int pairok_rows(int a,int b){ int p=0,m=0; for(int j=0;j<N;j++) if(B[a][j]&&B[b][j]){ if(B[a][j]*B[b][j]>0)p++; else m++;} return p<=N/2&&m<=N/2; }
static int pairok_cols(int a,int b){ int p=0,m=0; for(int i=0;i<N;i++) if(B[i][a]&&B[i][b]){ if(B[i][a]*B[i][b]>0)p++; else m++;} return p<=N/2&&m<=N/2; }
// triple: types t in 0..3 = sign pattern (1,s1,s2) with s1=t&1?-1:1, s2=t&2?-1:1, up to column sign
static int masks[3][3][3];
static void make_masks(void) {
  for(int a=-1;a<=1;a++) for(int b=-1;b<=1;b++) for(int c=-1;c<=1;c++) {
    int m=0;
    for(int t=0;t<4;t++) {
      int s1=(t&1)?-1:1, s2=(t&2)?-1:1;
      for(int g=-1;g<=1;g+=2)
        if((!a||a==g) && (!b||b==g*s1) && (!c||c==g*s2)) m|=1<<t;
    }
    assert(m);
    masks[1+a][1+b][1+c]=m;
  }
}
static int get(int dir,int line,int k){ return dir==0?B[line][k]:B[k][line]; }
static int triple(int dir,int a,int b,int c){
  int cntm[16]; memset(cntm,0,sizeof cntm);
  for(int k=0;k<N;k++){
    int va=get(dir,a,k), vb=get(dir,b,k), vc=get(dir,c,k);
    cntm[masks[1+va][1+vb][1+vc]]++;
  }
  /* For each set T of types count columns restricted to T. */
  for(int bit=1;bit<16;bit*=2) {
    for(int t=0;t<16;t++) if(t&bit) cntm[t]+=cntm[t^bit];
  }
  for(int t=1;t<16;t++) if(cntm[t]>__builtin_popcount((unsigned)t)*2) return 0;
  return 1;
}
static int passes(int lvl,int i,int j){
  for(int k=0;k<N;k++) if(k!=i && !pairok_rows(i,k)) return 0;
  for(int k=0;k<N;k++) if(k!=j && !pairok_cols(j,k)) return 0;
  if(lvl==2){
    for(int k=0;k<N;k++) for(int l=k+1;l<N;l++){ if(k==i||l==i) continue; if(!triple(0,i,k,l)) return 0; }
    for(int k=0;k<N;k++) for(int l=k+1;l<N;l++){ if(k==j||l==j) continue; if(!triple(1,j,k,l)) return 0; }
  }
  return 1;
}
static int ord[6][N*N][2];
static void mkorders(void){
  int n=0; for(int i=0;i<N;i++)for(int j=0;j<N;j++){ord[0][n][0]=i;ord[0][n][1]=j;n++;}
  n=0; for(int i=0;i<N;i++)for(int jj=0;jj<N;jj++){int j=(i%2)?N-1-jj:jj; ord[1][n][0]=i;ord[1][n][1]=j;n++;}
  n=0; for(int m=0;m<N;m++) for(int i=0;i<N;i++)for(int j=0;j<N;j++) if((i>j?i:j)==m){ord[2][n][0]=i;ord[2][n][1]=j;n++;}
  n=0; for(int v=1;v<=2*N-1;v++) for(int i=0;i<N;i++)for(int j=0;j<N;j++) if(N-(i+1)+(j+1)==v){ord[3][n][0]=i;ord[3][n][1]=j;n++;}
  // inward spiral clockwise from top-left
  int top=0,bot=N-1,lef=0,rig=N-1; n=0;
  while(top<=bot&&lef<=rig){ for(int j=lef;j<=rig;j++){ord[4][n][0]=top;ord[4][n][1]=j;n++;} top++;
    for(int i=top;i<=bot;i++){ord[4][n][0]=i;ord[4][n][1]=rig;n++;} rig--;
    if(top<=bot){for(int j=rig;j>=lef;j--){ord[4][n][0]=bot;ord[4][n][1]=j;n++;} bot--;}
    if(lef<=rig){for(int i=bot;i>=top;i--){ord[4][n][0]=i;ord[4][n][1]=lef;n++;} lef++;} }
  for(int t=0;t<N*N;t++){ord[5][t][0]=ord[4][N*N-1-t][0];ord[5][t][1]=ord[4][N*N-1-t][1];}
}
int main(void){
  make_masks();
  for(int j=0;j<N;j++) cur[0][j]=1;
  gen(1);
  assert(cnt==151200);
  printf("dephased count %d\n",cnt);
  mkorders();
  const char*nm[6]={"rows","snake","squares","triangles","inward","outward"};
  int minfree1=1000;
  static int forced[6][3][200000];
  for(int o=0;o<6;o++) for(int lvl=1;lvl<=2;lvl++){
    // sum 2^{f}, store as big: use counts histogram of f
    long long hist[65]; memset(hist,0,sizeof hist);
    for(int h=0;h<cnt;h++){
      memset(B,0,sizeof B); int f=0;
      for(int t=0;t<N*N;t++){ int i=ord[o][t][0],j=ord[o][t][1]; B[i][j]=-M[h][i][j];
        if(!passes(lvl,i,j)) f++;
        B[i][j]=M[h][i][j];
      }
      assert(f<=49);
      hist[f]++; forced[o][lvl][h]=f;
      if(o==0&&lvl==1&&64-f<minfree1) minfree1=64-f; }
    /* Each of the 15 positions introducing a new row or column is
       free. All contributions have denominator 2^49. */
    unsigned long long s=0;
    for(int f=0;f<=49;f++) {
      assert((unsigned long long)hist[f]<=(1ULL<<(49-f)));
      s+=(unsigned long long)hist[f]<<f;
    }
    assert(s<=(1ULL<<49));
    // reduce s/2^49
    int e=49; while(e>0 && (s&1)==0){ s>>=1; e--; }
    const int num[6][2]={{3411,2033},{57537,65071},{3411,2033},
                         {3411,2033},{29732309,31905},{9657,64735}};
    const int exp[6][2]={{16,11},{20,16},{16,11},{16,11},{29,15},{18,16}};
    assert(s==(unsigned long long)num[o][lvl-1] && e==exp[o][lvl-1]);
    printf("%s level %d: p = %llu / 2^%d\n",nm[o],lvl,(unsigned long long)s,e);
  }
  printf("min coins rows level1 = %d\n",minfree1);
  int same=1; for(int h=0;h<cnt;h++) if(forced[0][1][h]!=forced[2][1][h]||forced[0][2][h]!=forced[2][2][h]) same=0;
  printf("rows vs squares per-matrix forced counts identical: %d\n",same);
  assert(same && minfree1==31);
  return 0;
}
