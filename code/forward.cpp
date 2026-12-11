// Forward computation of the same recurrence as flow_certificate.cpp (same five-term formula; different
// evaluation order and terminal recursion), so it checks the arithmetic, not the derivation.
// Build: g++ -O3 -std=c++17 -fopenmp forward.cpp -lgmpxx -lgmp -o forward ; add -DSECOND for q = 121/20, N = 48.
// Runs used in the paper (the round count must be given explicitly; the default is 1900):
//   ./forward 1900            exact value at 601/100           -> evidence/forward.log
//   ./forward2 2600 1800      1,800-bit enclosure at 121/20    -> evidence/forward2.log
//   ./forward2 2600           exact value at 121/20            -> evidence/exact2.log
// Exact signed integer computation; the optional second argument enables a rigorous fixed-point enclosure.
#include <algorithm>
#include <map>
#include <gmpxx.h>
#include <cassert>
#include <vector>
#include <iostream>
#include <numeric>
#include <string>
#include <cstdlib>
using namespace std;
using Big=mpz_class;
using Part=vector<int>;
using State=pair<int,Part>; // full size of hub block; sizes of other blocks
#ifdef SECOND
const int Q=121, D=20, sockets=48, shift=12;
#else
const int Q=601, D=100, sockets=46, shift=14;
#endif
map<Part,Big> cache;
// Multiply terminal by D^(socket count/2). Pair the first socket of a smallest block.
Big endweight(Part b){
    if (b.empty()) return 1;
    sort(b.begin(),b.end());
    if(b.front()==1) return 0;
    if(cache.count(b)) return cache.at(b);
    Big ans=0;
    for(unsigned j=0;j<b.size();++j){
        int ways=b[j]-(j==0);
        Part c=b;
        --c[0]; --c[j];
        if(j){
            Part merged=c;
            merged[j]+=merged[0]; merged.erase(merged.begin());
            ans+=ways*D*(endweight(merged)-endweight(c));
        } else {
            if(c[0]==0) c.erase(c.begin());
            ans+=ways*(Q-D)*endweight(c);
        }
    }
    return cache[b]=ans;
}
int main(int argc,char**argv){
    int steps=argc>1?atoi(argv[1]):1900;
    int bits=argc>2?atoi(argv[2]):0;
    vector<State> states;
    map<State,int> number;
    vector<vector<pair<int,int>>> in;
    auto idx=[&](int h,Part z){
        int n=states.size();
        assert(h+accumulate(z.begin(),z.end(),0)==sockets && h>1);
        sort(z.begin(),z.end());
        if(number.emplace(State{h,z},n).second){states.emplace_back(h,z);in.emplace_back();}
        return number.at({h,z});
    };
    Part initial(sockets==48?15:13,3);if(sockets==46)initial.push_back(4);
    idx(3,initial);
    int norm=0,nnz=0;
    for(int i=0;i<(int)states.size();i++){
        auto [h,v]=states[i];
        map<int,int> row;
        auto add=[&](int factor,int newhub,Part p,initializer_list<int> more){
            if(newhub==1) return;
            for(int t:more){if(t==1)return;if(t)p.push_back(t);}
            row[idx(newhub,p)]+=factor;
        };
        // Independent contraction expansion, multiplicities taken one block at a time.
        add((h-1)*(Q-3*D),h,v,{});
        add((h-1)*D,2,v,{h-2});
        for(int j=0;j<(int)v.size();j++){
            Part p=v;
            int k=p[j];p.erase(p.begin()+j);
            add(k*D,h+k,p,{});
            add(-k*D,h,p,{k});
            add(-k*D,h+1,p,{k-1});
            add(-k*D,k+1,p,{h-1});
            add(k*D,2,p,{h-1,k-1});
        }
        int s=0;
        for(auto [j,c]:row) if(c){s+=abs(c);in[j].emplace_back(i,c);nnz++;}
        norm=max(s,norm);
    }
    cout<<"states "<<states.size()<<" nnz "<<nnz<<" max row l1 "<<norm<<endl;
    int n=states.size();
    vector<Big> a(n),b(n),t(n);
    Big maxcap=0,err=0;
    a[0]=Big(1)<<bits;
    for(int i=0;i<n;i++){
        Part p=states[i].second;p.push_back(states[i].first);
        t[i]=endweight(p);
        if(abs(t[i])>maxcap) maxcap=abs(t[i]);
    }
    for(int r=1;r<=steps;r++){
        #pragma omp parallel for schedule(dynamic,128)
        for(int j=0;j<n;j++){
            b[j]=0;
            for(auto [i,c]:in[j]){
                if(c<0) mpz_submul_ui(b[j].get_mpz_t(),a[i].get_mpz_t(),-c);
                else mpz_addmul_ui(b[j].get_mpz_t(),a[i].get_mpz_t(),c);
            }
            if(bits) b[j]>>=shift;
        }
        if(bits) err=((norm*err)>>shift)+n;
        a.swap(b);
        if(r%250==0||r==steps){
            Big u=0;
            for(int i=0;i<n;i++)u+=a[i]*t[i];
            cout<<"step "<<r<<" sign "<<sgn(u)<<" bits "<<mpz_sizeinbase(u.get_mpz_t(),2)<<" certified negative "<<(u+err*maxcap<0)<<endl;
            if(r==steps){
                cout<<"value "<<u<<"\nabsolute error at most "<<err*maxcap<<endl;
                if(u+err*maxcap>=0) return 1;
            }
        }
    }
}
