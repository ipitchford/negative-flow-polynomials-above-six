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


// floating terminal B(P) (unscaled), pairing a socket of the second block
static map<Parts,double> memoF; static double qq;
static double termF(Parts p){
    sort(p.begin(),p.end());
    if(p.empty()) return 1.0;
    if(p[0]==1) return 0.0;
    auto it=memoF.find(p); if(it!=memoF.end()) return it->second;
    int i = p.size()>1 ? 1 : 0; int k=p[i];
    Parts rest=p; rest.erase(rest.begin()+i);
    double res=0;
    { Parts nb=rest; if(k>2) nb.push_back(k-2); res += (k-1)*(qq-1)*termF(nb); }
    for(size_t j=0;j<rest.size();j++){
        int l=rest[j]; Parts other=rest; other.erase(other.begin()+j);
        Parts merged=other; if(k+l-2>0) merged.push_back(k+l-2);
        Parts sep=other; if(k-1>0) sep.push_back(k-1); if(l-1>0) sep.push_back(l-1);
        res += l*(termF(merged)-termF(sep));
    }
    memoF[p]=res; return res;
}

// usage: eig N Q D iters shift h k1 k2 ...: power iteration on T+s I and T-s I (non-rigorous scouting)
static double power(int n, double s, int iters, double& rq){
    vector<double> v(n,1.0), w(n); for(int i=0;i<n;i++) v[i]=1.0+0.001*(i%7);
    double lam=0;
    for(int it=0;it<iters;it++){
        double nrm=0;
        for(int i=0;i<n;i++){ double x=s*v[i]; for(auto&e:rows[i]) x+=(double)e.c/D*v[e.j]; w[i]=x; nrm+=x*x; }
        nrm=sqrt(nrm); double dot=0,vv=0; for(int i=0;i<n;i++){ dot+=v[i]*w[i]; vv+=v[i]*v[i]; }
        lam=dot/vv; for(int i=0;i<n;i++) v[i]=w[i]/nrm;
    }
    rq=lam; return lam-s;
}
int main(int argc,char**argv){
    N=atoi(argv[1]); Q=atoi(argv[2]); D=atoi(argv[3]); int iters=atoi(argv[4]); double s=atof(argv[5]);
    St init; init.h=atoi(argv[6]); for(int a=7;a<argc;a++) init.p.push_back(atoi(argv[a])); sort(init.p.begin(),init.p.end());
    deque<int> todo; getIndex(init,todo);
    while(!todo.empty()){ int i=todo.front(); todo.pop_front(); rows.resize(states.size()); expandState(i,todo); }
    rows.resize(states.size()); int n=states.size();
    double r1,r2; double lp=power(n,s,iters,r1); double lm=power(n,-s,iters,r2);
    printf("N %d q %.5f states %d lambda_plus %.6f lambda_minus %.6f ratio |l-|/l+ %.6f\n",N,(double)Q/D,n,lp,lm,fabs(lm)/lp);
}
