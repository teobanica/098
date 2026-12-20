// Exact greedy comparison of two scores for four words of length twelve.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <random>
#include <vector>
using namespace std;
using U=uint64_t;
using I=int64_t;
int p[4096][7]; // shifted and scaled word correlations
struct Score {I energy,det;};
Score score(U w){
    I c[7]={};
    for(int r=0;r<4;++r){
        for(int t=0;t<=6;++t) c[t]+=p[w&4095][t];
        w>>=12;
    }
    I a=c[0],b=c[1],d=c[2],e=c[3],f=c[4],g=c[5],h=c[6];
    I E=2*(b*b+d*d+e*e+f*f+g*g)+h*h;
    I t0=a+2*(b+d+e+f+g)+h, t6=a+2*(-b+d-e+f-g)+h;
    I t2=a+b-d-2*e-f+g+h, t3=a-2*d+2*f-h, t4=a-b-d+2*e-f-g+h;
    I t15=(a+d-f-h)*(a+d-f-h)-3*(b-g)*(b-g);
    assert(t0>=0 && t6>=0 && t2>=0 && t3>=0 && t4>=0 && t15>=0);
    I k=t2*t3*t4*t15;
    I D=t0*t6*k*k;
    assert(D>=0 && D<=8916100448256LL && ((E==0)==(D==8916100448256LL)));
    return {E,D};
}
U encode(U a,U b,U c,U d){return a+(b<<12)+(c<<24)+(d<<36);}
int main(){
    for(int i=0;i<4096;i++)for(int t=0;t<=6;t++){
        int r=((i<<t)|(i>>(12-t)))&4095;
        int v=12-2*__builtin_popcount(r^i);
        assert(v%4==0);p[i][t]=v/4;
    }
    assert(score(encode(7,107,107,691)).det==7096803630917LL);
    assert(score(encode(15,67,691,691)).det==6779695852800LL);
    mt19937_64 g(20261211);
    cout<<"trial,start,primary,fallback,hit,scans,changes,alternate_moves,final_e,final_d\n";
    for(int trial=0;trial<10000;trial++){
        U start=g()&((U(1)<<48)-1);
        for(int first:{0,1})for(int alt:{0,1}){
            U w=start;Score now=score(w);
            vector<U> seen={w};
            int scans=0,sw=0;
            while(now.energy>0 && scans<64){
                ++scans;
                I lo=now.energy,hi=now.det;
                U best[2]={w,w};
                for(int j=0;j<48;j++){
                    U z=w^(U(1)<<j);
                    if(find(seen.begin(),seen.end(),z)!=seen.end())continue;
                    Score s=score(z);
                    if(s.energy<lo){lo=s.energy;best[0]=z;}
                    if(s.det>hi){hi=s.det;best[1]=z;}
                }
                U v=best[first];
                if(v==w && alt && best[1-first]!=w){v=best[1-first];sw++;}
                if(v==w)break;
                w=v;seen.push_back(w);now=score(w);
            }
            cout<<trial<<","<<start<<","<<("ED"[first])<<","<<alt<<","<<(now.energy==0)
                <<","<<scans<<","<<seen.size()-1<<","<<sw<<","<<now.energy<<","<<now.det<<"\n";
        }
    }
}
