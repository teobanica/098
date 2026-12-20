// One random start, common budget, exact integer Gram calculations.
#include <algorithm>
#include <cassert>
#include <iostream>
#include <random>
#include <vector>
using namespace std;
struct Dice{
    mt19937_64 g;
    explicit Dice(unsigned seed):g(seed){}
    int operator()(unsigned long long n){
        auto x=g();while(x<(-n)%n)x=g();return int(x%n);
    }
};
using Mat=vector<vector<int>>;
int sq(int x){return x*x;}
int gram(const Mat &h,Mat &g){
    int n=h.size(),s=0;
    for(int i=0;i<n;i++) for(int j=0;j<i;j++){
        int p=0; for(int k=0;k<n;k++) p+=h[i][k]*h[j][k];
        g[i][j]=g[j][i]=p;
        s+=2*p*p;
    }
    return s;
}
int main(){
    cout<<"n,space,plateau,trial,first_hit,final_squared_error\n";
    for(int n:{8,12,16,20,24,28,32,36,40,44,48,64}) for(int type=0;type<3;type++)
    for(int it=0;it<500;it++) for(int ties=0;ties<=1;ties++){
        Dice pick(500000*n+10000*type+it);
        int hit=0,E=0;
        if(type!=2){
            Mat h(n,vector<int>(n,1)), g(n,vector<int>(n)); // columns
            for(int i=0;i<n;i++){
                if(!type){for(int &x:h[i]) x=1-2*pick(2);}
                else if(i){
                    for(int j=0;j<n/2;j++)h[i][j]=-1;
                    for(int j=n;j>1;j--)swap(h[i][j-1],h[i][pick(j)]);
                }
            }
            E=gram(h,g);
            vector<int> p(n);
            while(E>0 && hit<2048){
                hit++;
                int i=type+pick(n-type),a=pick(n),b=0;
                if(type)do{b=pick(n);}while(h[i][a]==h[i][b]);
                int d=0;
                for(int j=0;j<n;j++)if(j!=i){
                    p[j]=g[i][j]-2*h[i][a]*h[j][a]-(type?2*h[i][b]*h[j][b]:0);
                    d+=2*(sq(p[j])-sq(g[i][j]));
                }
                if(d<0 || (ties&&d==0)){
                    E+=d; h[i][a]*=-1;if(type)h[i][b]*=-1;
                    for(int j=0;j<n;j++) if(j!=i)g[i][j]=g[j][i]=p[j];
                }
            }
            assert(E==gram(h,g));
        } else {
            int q=n/4;
            Mat a(4,vector<int>(q));for(auto &u:a)for(int &x:u)x=1-2*pick(2);
            auto correlations=[&](){
                vector<int> b(q);
                for(int t=1;t<q;t++) for(auto &u:a)
                    for(int j=0;j<q;j++)b[t]+=u[j]*u[(j+t)%q];
                return b;
            };
            auto power=[&](const vector<int> &b){int s=0;for(int x:b)s+=sq(x);return n*s;};
            vector<int> b=correlations(),c(q);
            E=power(b);
            while(E>0 && hit<2048){
                hit++;
                auto &u=a[pick(4)];int j=pick(q);
                for(int t=1;t<q;t++) c[t]=b[t]-2*u[j]*(u[(j+t)%q]+u[(j+q-t)%q]);
                int F=power(c);
                if(F<E || (ties&&E==F)){E=F;swap(b,c);u[j]*=-1;}
            }
            assert(E==power(correlations()));
        }
        cout<<n<<","<<("FSW"[type])<<","<<ties<<","<<it<<","<<(E?-1:hit)<<","<<E<<"\n";
    }
}
