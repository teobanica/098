/* Order-8 check for Section 11.
   Claude's independent enumeration in holes.c counts locally passing
   boards using all 15 Hall inequalities for each affected triple.
   Our extension checks every filling of every surviving board, distinguishes
   trades from traps and compares the latter with the predicted crosses.
   Compile with cc -O3 -std=c11 holes.c -o holes and run ./holes. */
#include <assert.h>
#include <stdio.h>
#include <string.h>
#ifdef NDEBUG
#error Run with assertions enabled
#endif
enum { N=8 };
static int H[N][N], B[N][N];

static int dot(int i,int j) {
    return __builtin_popcount((unsigned)(i&j))&1;
}
static int get(int d,int i,int j) {
    return d ? B[j][i] : B[i][j];
}
static int pair(int d,int i) {
    int pos=0,neg=0;
    for (int j=0;j<N;j++) {
        int p=get(d,0,j)*get(d,i,j);
        pos+=(p>0);
        neg+=(p<0);
    }
    return pos<=4 && neg<=4;
}
static int triple(int d,int b,int c) {
    int count[16]={0};
    for (int j=0;j<N;j++) {
        int a0=get(d,0,j),a1=get(d,b,j),a2=get(d,c,j),mask=0;
        for (int t=0;t<4;t++) {
            int s1=(t&1)?-1:1,s2=(t&2)?-1:1;
            for (int g=-1;g<=1;g+=2)
                if ((!a0 || a0==g) && (!a1 || a1==g*s1) && (!a2 || a2==g*s2))
                    mask|=1<<t;
        }
        assert(mask!=0);
        count[mask]++;
    }
    for (int t=1;t<16;t++) {
        int needed=0;
        for (int m=1;m<16;m++) if ((m&t)==m) needed+=count[m];
        if (needed>2*__builtin_popcount((unsigned)t)) return 0;
    }
    return 1;
}
static int passes(void) {
    /* All other pairs and triples still admit the original signs. */
    for (int i=1;i<N;i++) if (!pair(0,i) || !pair(1,i)) return 0;
    for (int i=1;i<N;i++) for (int j=i+1;j<N;j++)
        if (!triple(0,i,j) || !triple(1,i,j)) return 0;
    return 1;
}
static int hadamard(void) {
    for (int i=1;i<N;i++) for (int j=0;j<i;j++) {
        int p=0;
        for (int k=0;k<N;k++) p+=B[i][k]*B[j][k];
        if (p) return 0;
    }
    return 1;
}
static int completions(int n,const int *cells) {
    int count=0;
    /* Keep the reversed center and independently choose each other sign. */
    for (int mask=0;mask<(1<<n);mask++) {
        for (int h=0;h<n;h++) {
            int i=cells[h]/N,j=cells[h]%N;
            B[i][j]=((mask>>h)&1)?-H[i][j]:H[i][j];
        }
        if (hadamard()) {
            assert(mask==(1<<n)-1); /* Every missing sign has been reversed. */
            count++;
        }
    }
    return count;
}
static int cross(int n,const int *cells) {
    int matches=0;
    if (n!=7) return 0;
    /* There are 7*3 choices of a,b. The seven sites other than the
       center must be three on each arm plus the single off-axis site. */
    for (int a=1;a<N;a++) for (int b=1;b<N;b++) if (!dot(a,b)) {
        int found=0;
        for (int h=0;h<n;h++) {
            int i=cells[h]/N,j=cells[h]%N;
            found+=(!i && !dot(a,j)) || (!j && !dot(i,b)) || (i==a && j==b);
        }
        matches+=(found==7);
    }
    return matches;
}
static void check(int n) {
    int cells[7],tried=0,passing=0,trades=0,traps=0;
    /* Enumerate n-subsets of cells 1 through 63 in lexicographic order. */
    for (int k=0;k<n;k++) cells[k]=k+1;
    for (;;) {
        memcpy(B,H,sizeof B);
        B[0][0]=-1;
        for (int h=0;h<n;h++) B[cells[h]/N][cells[h]%N]=0;
        tried++;
        if (passes()) {
            passing++;
            int count=completions(n,cells);
            assert(count<=1);
            assert(cross(n,cells)==1-count);
            if (count) trades++;
            else traps++;
        }
        int k=n-1;
        while (k>=0 && cells[k]==63-(n-1-k)) k--;
        if (k<0) break;
        cells[k]++;
        for (int l=k+1;l<n;l++) cells[l]=cells[l-1]+1;
    }
    printf("%d holes including (0,0): %d tried, %d pass, %d trades, %d traps\n",
           n+1,tried,passing,trades,traps);
    if (n==6) assert(tried==67945521 && !passing);
    if (n==7) assert(tried==553270671 && passing==108 && trades==87 && traps==21);
}
int main(void) {
    for (int i=0;i<N;i++) for (int j=0;j<N;j++) H[i][j]=dot(i,j)?-1:1;
    check(6);
    check(7);
    return 0;
}
