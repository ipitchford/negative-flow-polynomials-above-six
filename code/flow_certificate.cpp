// Integer sign certificate for the averaged flow polynomial.
// Build with  g++ -O3 -std=c++17 -fopenmp flow_certificate.cpp -lgmpxx -lgmp -o flow_certificate
// Run with    OMP_NUM_THREADS=4 ./flow_certificate
// Removing -fopenmp gives the same deterministic result on one thread.
#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <map>
#include <numeric>
#include <utility>
#include <vector>
#include <gmpxx.h>

using namespace std;
using Z = mpz_class;
using Parts = vector<int>;
using State = pair<int,Parts>;   // marked block size (including hub), other block sizes
constexpr int N=46, num=601, den=100, rounds=1900, precision=1200, shift=14;
static_assert(N%2==0 && num>=3*den && num<=7*den);
constexpr int bound=5*den*(N-1);
const State target=[](){ Parts p(13,3); p.push_back(4); return State{3,p}; }();

void require(bool ok){ if(!ok){cerr<<"Certificate check failed\n"; exit(1);} }

// B(p) = den^(sum(p)/2) times the sum over all terminal pairings.
map<Parts,Z> memo;
Z terminal(Parts p){
    sort(p.begin(),p.end());
    if(p.empty()) return 1;
    if(p.front()==1) return 0;
    auto found=memo.find(p);
    if(found!=memo.end()) return found->second;
    Parts r=p;
    int k=r.back(); r.pop_back();  // choose a particular socket in a largest block
    Parts t=r;
    if(k>2) t.push_back(k-2);
    Z b=(k-1)*(num-den)*terminal(t);  // partner in its own block
    for(size_t j=0;j<r.size();j++){
        int ell=r[j];
        t=r; t[j]=k+ell-2;          // merge
        b+=ell*den*terminal(t);
        t=r; t[j]--; t.push_back(k-1); // keep separate
        b-=ell*den*terminal(t);
    }
    memo.emplace(p,b);
    return b;
}

// Enumerate all multisets of parts >= 2 of a given sum.
map<State,int> index_of;
void enumerate(int h,int remaining,int lower,Parts& p){
    if(!remaining){
        int next=int(index_of.size());
        index_of.emplace(State{h,p},next);
    }
    for(int k=lower;k<=remaining;k++){
        p.push_back(k);
        enumerate(h,remaining-k,k,p);
        p.pop_back();
    }
}

// Collect a row of the integer matrix M = den*T.
using Row=vector<pair<int,int>>;
Row transition(int h,const Parts& p){
    map<int,int> coeff;
    auto add=[&](int weight,int mark,Parts rest, int a=0,int b=0){
        if(a==1 || b==1) return; // singleton rule
        if(a) rest.push_back(a);
        if(b) rest.push_back(b);
        sort(rest.begin(),rest.end());
        coeff[index_of.at({mark,rest})]+=weight;
    };
    add((h-1)*(num-3*den),h,p);
    add((h-1)*den,2,p,h-2);
    for(size_t j=0;j<p.size();j++){
        Parts rest=p;
        int k=rest[j], c=k*den;
        rest.erase(rest.begin()+j);
        add( c,h+k,rest);
        add(-c,h,rest,k);
        add(-c,h+1,rest,k-1);
        add(-c,k+1,rest,h-1);
        add( c,2,rest,h-1,k-1);
    }
    Row row;
    int norm=0;
    for(auto [i,c]:coeff) if(c){row.emplace_back(i,c); norm+=abs(c);}
    require(norm<=bound);
    return row;
}

int main(){
    Parts tmp;
    for(int h=2;h<=N;h++) enumerate(h,N-h,2,tmp);
    const int n=int(index_of.size());
    vector<Row> M(n);
    vector<Z> v(n),w(n);
    size_t entries=0;
    for(const auto& [s,i]:index_of){
        const auto& [h,p]=s;
        M[i]=transition(h,p);
        entries+=M[i].size();
        Parts all=p; all.push_back(h);
        v[i]=terminal(all)<<precision;
    }
    const int id=index_of.at(target);
    cout<<"sockets "<<N<<" q "<<num<<"/"<<den<<" rounds "<<rounds<<'\n'
        <<"states "<<n<<" nonzeros "<<entries<<" bound "<<bound<<'\n'
        <<"terminal_unshifted "<<(v[id]>>precision)<<endl;

    Z err=0;
    for(int r=1;r<=rounds;r++){
        #pragma omp parallel for schedule(static)
        for(int i=0;i<n;i++){
            w[i]=0;
            for(auto [j,c]:M[i]){
                if(c>0) mpz_addmul_ui(w[i].get_mpz_t(),v[j].get_mpz_t(),c);
                else mpz_submul_ui(w[i].get_mpz_t(),v[j].get_mpz_t(),-c);
            }
            // GMP floor division including for negative integers.
            mpz_fdiv_q_2exp(w[i].get_mpz_t(),w[i].get_mpz_t(),shift);
        }
        v.swap(w);
        err=((bound*err)>>shift)+2;
        if(r%100==0 || r==rounds)
            cout<<"round "<<r<<" sign "<<sgn(v[id])<<" magnitude_bits "
                <<mpz_sizeinbase(v[id].get_mpz_t(),2)<<" error_bits "
                <<mpz_sizeinbase(err.get_mpz_t(),2)<<endl;
    }
    cout<<"value "<<v[id]<<"\nerror "<<err<<endl;
    require(v[id]+err<0);
    cout<<"PASS: sum of flow polynomials is strictly negative."<<endl;
}
