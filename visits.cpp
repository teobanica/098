// Fixed orders: exhaustive probabilities modulo row and column signs.
// Monte Carlo: shared priority permutations and proposed signs.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <random>
#include <string>
#include <utility>
#include <vector>
using namespace std;
using U=uint64_t;
using Order=vector<pair<int,int>>;
int weight(U a){return __builtin_popcountll(a);}
U bit(int j){return U(1)<<j;}
const vector<string> names={"rows","snake","squares","triangle","in","out","random","cross","arm"};
Order path(int n,int mode){
    Order p;
    if(mode==7 || mode==8){
        assert(n==8);
        auto arm=[](int x){return x==0||x==3||x==4||x==7;};
        Order tail;
        for(int r=1;r<=n;r++)for(int s=1;s<=n;s++){
            int i=r%n,j=s%n;
            if((!i&&arm(j))||(!j&&arm(i))||(i==3&&j==3)){
                if(i||j)tail.emplace_back(i,j);
            } else p.emplace_back(i,j);
        }
        assert(p.size()==56);
        p.emplace_back(0,0);
        p.insert(p.end(),tail.begin(),tail.end());
        if(mode==8){
            auto a=find(p.begin()+57,p.end(),make_pair(4,0));
            assert(a!=p.end());
            iter_swap(p.begin()+56,a);
        }
    } else if(mode==4 || mode==5){
        for(int a=0;a<n/2;a++){
            int b=n-1-a;
            for(int j=a;j<b;j++) p.emplace_back(a,j);
            for(int i=a;i<b;i++) p.emplace_back(i,b);
            for(int j=b;j>a;j--) p.emplace_back(b,j);
            for(int i=b;i>a;i--) p.emplace_back(i,a);
        }
        if(mode==5) reverse(p.begin(),p.end());
    } else {
        for(int i=0;i<n;i++) for(int j=0;j<n;j++)
            p.emplace_back(i, mode==1 && i%2 ? n-1-j : j);
        if(mode==2 || mode==3) stable_sort(p.begin(),p.end(),[&](auto a,auto b){
            auto key=[&](auto z){auto [i,j]=z; return mode==2?max(i,j):j+n-1-i;};
            return key(a)<key(b);
        });
    }
    assert(int(p.size())==n*n);
    return p;
}
struct Lines {
    U known[64]={}, neg[64]={};
    void set(int i,int j,int x){
        known[i]|=bit(j); neg[i]=(neg[i]&~bit(j))|(U(x)<<j);
    }
    // Test only constraints involving the new entry.
    int test(int i,int j,int n,int level) const {
        U agree[64], differ[64];
        for(int b=0;b<n;b++) if(i!=b){
            U m=known[i]&known[b], d=(neg[i]^neg[b])&m;
            agree[b]=m^d; differ[b]=d;
            if((known[b]&bit(j)) && (weight(d)>n/2 || weight(m^d)>n/2)) return 1;
        }
        if(level==1) return 0;
        for(int b=0;b<n;b++) if(b!=i) for(int c=0;c<b;c++) if(c!=i){
            if(!((known[b]|known[c])&bit(j))) continue;
            U m=known[b]&known[c], d=(neg[b]^neg[c])&m;
            for(int x=0;x<2;x++) for(int y=0;y<2;y++){
                U ib=x?differ[b]:agree[b], ic=y?differ[c]:agree[c];
                U reject=(x?agree[b]:differ[b]) | (y?agree[c]:differ[c]) | ((x^y)?m^d:d);
                if(weight(ib&ic)>n/4 || weight(reject)>3*n/4) return 2;
            }
        }
        return 0;
    }
};
struct Board {
    Lines rows,cols;
    void set(int i,int j,int x){rows.set(i,j,x);cols.set(j,i,x);}
    int put(int i,int j,int x,int n,int level){
        set(i,j,x);
        int a=rows.test(i,j,n,level),b=cols.test(j,i,n,level);
        if(a==1||b==1) return 1;
        return max(a,b);
    }
    void verify(int n){
        for(int i=0;i<n;i++) for(int b=0;b<i;b++)
            assert(weight(rows.neg[i]^rows.neg[b])==n/2 && weight(cols.neg[i]^cols.neg[b])==n/2);
    }
};
using Matrix=array<int,8>;
void generate(vector<Matrix>& list,Matrix &h,int n,int i){
    if(i==n){list.push_back(h);return;}
    assert(i>=0 && i<8);
    for(int row=0;row<(1<<n);row+=2){
        int j=0;
        while(j<i && weight(row^h[j])==n/2) j++;
        if(j==i){h.at(i)=row;generate(list,h,n,i+1);}
    }
}
struct PathData {U key,free[3];};
void exact(int n,bool cross=false){
    vector<Matrix> list; Matrix h={};
    generate(list,h,n,1);
    assert(list.size()==(n==4?6:151200));
    for(int mode=cross?7:0;mode<(cross?9:6);mode++){
        Order p=path(n,mode);
        vector<PathData> v;
        for(auto &a:list){
            int r[8],c[8]; fill_n(r,n,-1);fill_n(c,n,-1);
            Board state; PathData b={};
            for(auto [i,j]:p){
                int x=(a[i]>>j)&1;
                bool fresh=r[i]<0||c[j]<0;
                if(r[i]<0&&c[j]<0){assert(i==p[0].first&&j==p[0].second);r[i]=0;}
                if(r[i]<0) r[i]=x^c[j];
                if(c[j]<0) c[j]=x^r[i];
                x^=r[i]^c[j]; b.key=(b.key<<1)|x;
                int wrong=state.put(i,j,1-x,n,2);
                for(int l=0;l<=2;l++) b.free[l]=(b.free[l]<<1)|U(!fresh && (wrong==0||wrong>l));
                state.set(i,j,x);
            }
            state.verify(n);v.push_back(b);
        }
        sort(v.begin(),v.end(),[](auto &a,auto &b){return a.key<b.key;});
        int d=(n-1)*(n-1); U den=bit(d);
        U survival[3][65]={};
        for(size_t h=0;h<v.size();h++){
            if(h) assert(v[h-1].key!=v[h].key);
            int lcp=h?__builtin_clzll(v[h].key^v[h-1].key)-(64-n*n):-1;
            for(int t=lcp+1;t<=n*n;t++) for(int l=0;l<3;l++){
                int choices=t?weight(v[h].free[l]>>(n*n-t)):0;
                survival[l][t]+=bit(d-choices);
            }
        }
        for(int l=0;l<=2;l++){
            assert(survival[l][0]==den);
            for(int t=1;t<=n*n;t++){
                assert(survival[l][t]<=survival[l][t-1]);
                if(l) assert(survival[l-1][t]<=survival[l][t]);
            }
            for(int t=0;t<=n*n;t++)
                cout<<n<<","<<names[mode]<<","<<l<<","<<t<<","<<survival[l][t]<<","<<den<<"\n";
        }
    }
}
U uniform_below(mt19937_64 &g,U n){
    U u; do{u=g();}while(u<(-n)%n);return u%n;
}
void simulate(int n,int trials){
    for(int mode=0;mode<=6;mode++){
        Order p=path(n,mode);
        mt19937_64 g(20261220+n),perm(20260000+n);
        for(int it=0;it<trials;it++){
            if(mode==6) for(int t=n*n;t>1;t--) swap(p[t-1],p[uniform_below(perm,t)]);
            U coins[64]={};for(int i=0;i<n;i++) coins[i]=g();
            for(int l=0;l<=2;l++){
                int done=0,forced=0,first=n*n+1;
                Board state;
                for(auto [i,j]:p){
                    int x=(coins[i]>>j)&1;
                    bool a=state.put(i,j,x,n,max(1,l))==0;
                    bool b=state.put(i,j,1-x,n,max(1,l))==0;
                    if((a!=b)&&first>n*n) first=done+1;
                    if(l==0?!a:(!a&&!b)) break;
                    if(a) state.set(i,j,x);
                    if(a!=b) forced++;
                    done++;
                }
                if(done==n*n) state.verify(n);
                cout<<n<<","<<names[mode]<<","<<l<<","<<it<<","<<done<<","<<first<<","<<forced<<"\n";
            }
        }
    }
}
int main(int argc,char **argv){
    if(argc==2 && string(argv[1])=="cross"){
        cout<<"n,order,rule,t,numerator,denominator\n";
        exact(8,true);
    } else if(argc==1){
        cout<<"n,order,rule,t,numerator,denominator\n";
        exact(4);exact(8);
    } else {
        if(argc!=3) return 1;
        int n=atoi(argv[1]),m=atoi(argv[2]);
        if(n<4 || n>64 || n%4 || m<=0) return 1;
        cout<<"n,order,rule,trial,filled,first_forced,forced_accepted\n";
        simulate(n,m);
    }
}
