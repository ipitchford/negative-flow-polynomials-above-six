// Independent multi-modular recomputation of X = D^(t+N/2) * A_t(initial state; Q/D).
// Written from scratch (not derived from the bundle's code):
//  * states are enumerated by breadth-first search from the initial state;
//  * one-round coefficients are generated mechanically by expanding the 8 subsets of the three
//    new colour equalities {x=r, y=s, r=s} with a union-find (weight (-1)^(3-|S|) q^(|S|-rank));
//  * terminal pairing sums pair a socket of the second block in sorted order;
//  * arithmetic is modulo 31-bit primes, 16 primes per pass, int64 accumulation.
// Output: one residue per prime, plus log2 of an a-priori bound on |X| (rigorous: ||M||_inf^t * max|C|).
// Usage: modular_crt N Q D t nprimes outfile [initial: h k1 k2 ...]
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cmath>
#include <vector>
#include <map>
#include <algorithm>
#include <deque>
#include <string>
using namespace std;
typedef vector<int> Parts;            // sorted ascending, parts >= 2
struct St { int h; Parts p; bool operator<(const St&o) const { return h!=o.h ? h<o.h : p<o.p; } };

static int N, Q, D, T;
static map<St,int> idx; static vector<St> states;
struct Ent { int j; int64_t c; };
static vector<vector<Ent>> rows;

static int getIndex(const St& s, deque<int>& todo){
    auto it=idx.find(s); if(it!=idx.end()) return it->second;
    int n=states.size(); idx[s]=n; states.push_back(s); todo.push_back(n); return n;
}

// coefficient in M = D*T : weight sign*mult*(qpow ? Q : D)
static void expandState(int i, deque<int>& todo){
    St s=states[i]; int h=s.h; const Parts& P=s.p;
    map<int,int64_t> acc;
    int nchoice = 1 + (int)P.size();
    for(int ch=0; ch<nchoice; ch++){
        bool same = (ch==0);
        int mult = same ? h-1 : P[ch-1];
        if(mult==0) continue;
        for(int S=0; S<8; S++){
            int par[4]={0,1,2,3};
            auto f=[&](int x){ while(par[x]!=x) x=par[x]; return x; };
            if(same) par[1]=0;
            int rank=0, ns=0;
            int ea[3]={0,1,2}, eb[3]={2,3,3};
            for(int b=0;b<3;b++) if(S>>b&1){ ns++; int ra=f(ea[b]), rb=f(eb[b]); if(ra!=rb){ par[ra]=rb; rank++; } }
            int sign = ((3-ns)%2) ? -1 : 1; int qpow = ns-rank;
            int cnt[4]={0,0,0,0};
            if(same) cnt[f(0)] += h-2; else { cnt[f(0)] += h-1; cnt[f(1)] += P[ch-1]-1; }
            cnt[f(2)] += 1; cnt[f(3)] += 1;
            bool zero=false; for(int c=0;c<4;c++) if(cnt[c]==1) zero=true;
            if(zero) continue;
            int hub = cnt[f(2)];
            Parts np;
            for(size_t j=0;j<P.size();j++) if(same || (int)j!=ch-1) np.push_back(P[j]);
            for(int c=0;c<4;c++) if(c!=f(2) && cnt[c]>0) np.push_back(cnt[c]);
            sort(np.begin(),np.end());
            int j=getIndex(St{hub,np},todo);
            acc[j] += (int64_t)sign*mult*(qpow? Q : D);
        }
    }
    for(auto& kv: acc) if(kv.second) rows[i].push_back({kv.first, kv.second});
}

// terminal C(P) = D^(|P|/2) * B(P) modulo p, pairing a socket of the second block
static map<Parts,uint32_t> memo; static uint32_t curp;
static uint32_t md(int64_t x){ int64_t r=x%(int64_t)curp; if(r<0) r+=curp; return (uint32_t)r; }
static uint32_t term(Parts p){
    sort(p.begin(),p.end());
    if(p.empty()) return 1 % curp;
    if(p[0]==1) return 0;
    auto it=memo.find(p); if(it!=memo.end()) return it->second;
    int i = p.size()>1 ? 1 : 0; int k=p[i];
    Parts rest=p; rest.erase(rest.begin()+i);
    int64_t res=0;
    { Parts nb=rest; if(k>2) nb.push_back(k-2); res = md(res + (int64_t)(k-1)*(Q-D)%curp * term(nb)); }
    for(size_t j=0;j<rest.size();j++){
        int l=rest[j]; Parts other=rest; other.erase(other.begin()+j);
        Parts merged=other; if(k+l-2>0) merged.push_back(k+l-2);
        Parts sep=other; if(k-1>0) sep.push_back(k-1); if(l-1>0) sep.push_back(l-1);
        res = md(res + (int64_t)l*D%curp * term(merged));
        res = md(res - (int64_t)l*D%curp * term(sep));
    }
    uint32_t r=md(res); memo[p]=r; return r;
}
// exact-magnitude terminal bound in log2 (doubles with upward slack are enough for a bound check)
static map<Parts,double> memoB;
static double termBoundLog2(Parts p){ // log2 of an upper bound on |C(P)|: sum of |coefficients| recursion
    sort(p.begin(),p.end());
    if(p.empty()) return 0.0;
    if(p[0]==1) return -1e300;
    auto it=memoB.find(p); if(it!=memoB.end()) return it->second;
    int i = p.size()>1 ? 1 : 0; int k=p[i];
    Parts rest=p; rest.erase(rest.begin()+i);
    vector<double> terms;
    { Parts nb=rest; if(k>2) nb.push_back(k-2); terms.push_back(log2((double)(k-1)*abs(Q-D)) + termBoundLog2(nb)); }
    for(size_t j=0;j<rest.size();j++){
        int l=rest[j]; Parts other=rest; other.erase(other.begin()+j);
        Parts merged=other; if(k+l-2>0) merged.push_back(k+l-2);
        Parts sep=other; if(k-1>0) sep.push_back(k-1); if(l-1>0) sep.push_back(l-1);
        terms.push_back(log2((double)l*D)+termBoundLog2(merged));
        terms.push_back(log2((double)l*D)+termBoundLog2(sep));
    }
    double mx=-1e300; for(double x:terms) mx=max(mx,x);
    double s=0; for(double x:terms) if(x>-1e299) s+=exp2(x-mx);
    double r = (mx<-1e299) ? -1e300 : mx + log2(s) + 1e-9; // tiny upward slack
    memoB[p]=r; return r;
}

static bool isPrime(uint32_t n){ if(n<2) return false; for(uint32_t d=2; (uint64_t)d*d<=n; d++) if(n%d==0) return false; return true; }

int main(int argc, char** argv){
    if(argc<8){ fprintf(stderr,"usage: modular_crt N Q D t nprimes outfile h k1 k2 ...\n"); return 2; }
    N=atoi(argv[1]); Q=atoi(argv[2]); D=atoi(argv[3]); T=atoi(argv[4]); int np=atoi(argv[5]); const char* out=argv[6];
    St init; init.h=atoi(argv[7]); for(int a=8;a<argc;a++) init.p.push_back(atoi(argv[a])); sort(init.p.begin(),init.p.end());
    int tot=init.h; for(int x:init.p) tot+=x; if(tot!=N){ fprintf(stderr,"socket count mismatch\n"); return 2; }
    deque<int> todo; getIndex(init,todo);
    while(!todo.empty()){ int i=todo.front(); todo.pop_front(); rows.resize(states.size()); expandState(i,todo); }
    rows.resize(states.size());
    size_t nnz=0; int64_t norm=0;
    for(auto& r: rows){ nnz+=r.size(); int64_t s=0; for(auto& e: r) s+=llabs(e.c); norm=max(norm,s); }
    int n=states.size();
    for(auto& r: rows){ if(r.size()>=65536){ fprintf(stderr,"row too long\n"); return 3; } for(auto& e: r) if(llabs(e.c)>=32768){ fprintf(stderr,"coefficient too large\n"); return 3; } }
    // a-priori bound: |X| <= norm^T * max_i |C(state_i)|
    double maxC=-1e300; for(auto& s: states){ Parts a=s.p; a.push_back(s.h); maxC=max(maxC,termBoundLog2(a)); }
    double boundLog2 = T*log2((double)norm) + maxC;
    FILE* fo=fopen(out,"w");
    fprintf(fo,"N %d Q %d D %d t %d initial %d",N,Q,D,T,init.h); for(int x:init.p) fprintf(fo," %d",x); fprintf(fo,"\n");
    fprintf(fo,"reachable_states %d nonzeros %zu max_row_l1 %lld log2_bound_on_|X| %.6f\n",n,nnz,(long long)norm,boundLog2);
    fflush(fo);
    fprintf(stderr,"states %d nnz %zu norm %lld log2bound %.3f\n",n,nnz,(long long)norm,boundLog2);
    // primes: largest below 2^31
    vector<uint32_t> primes; for(uint32_t c=2147483647u; (int)primes.size()<np; c-=2) if(isPrime(c)) primes.push_back(c);
    const int K=16;
    // CSR
    vector<int> rp(n+1,0), cj; vector<int64_t> cc; for(int i=0;i<n;i++){ rp[i+1]=rp[i]+rows[i].size(); for(auto&e:rows[i]){cj.push_back(e.j); cc.push_back(e.c);} }
    for(int base=0; base<np; base+=K){
        int kk=min(K,np-base);
        vector<uint32_t> ps(K,0); for(int k=0;k<kk;k++) ps[k]=primes[base+k]; for(int k=kk;k<K;k++) ps[k]=primes[base];
        vector<uint32_t> v((size_t)n*K), w((size_t)n*K);
        for(int k=0;k<K;k++){ curp=ps[k]; memo.clear(); for(int i=0;i<n;i++){ Parts a=states[i].p; a.push_back(states[i].h); v[(size_t)i*K+k]=term(a);} }
        for(int r=0;r<T;r++){
            for(int i=0;i<n;i++){
                // |c| < 2^15 (checked), v < 2^31: each term < 2^46 in modulus, rows have < 2^16 terms
                int64_t acc[K]; for(int k=0;k<K;k++) acc[k]=0;
                for(int e=rp[i];e<rp[i+1];e++){
                    const uint32_t* vj=&v[(size_t)cj[e]*K]; const int64_t c=cc[e];
                    for(int k=0;k<K;k++) acc[k]+=c*(int64_t)vj[k];
                }
                for(int k=0;k<K;k++){ int64_t r=acc[k]%(int64_t)ps[k]; if(r<0) r+=ps[k]; w[(size_t)i*K+k]=(uint32_t)r; }
            }
            v.swap(w);
        }
        for(int k=0;k<kk;k++) fprintf(fo,"p %u r %u\n",ps[k],v[(size_t)0*K+k]);
        fflush(fo);
        fprintf(stderr,"done primes %d..%d\n",base,base+kk-1);
    }
    fclose(fo);
    return 0;
}
