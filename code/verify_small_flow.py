from itertools import product
from functools import lru_cache
from collections import Counter
import math

def partitions(n,lo=2):
    if not n: yield ()
    for f in range(lo,n+1):
        yield from ((f,)+r for r in partitions(n-f,f))

def pairings(P):
    if not P:
        yield ()
        return
    for i in range(1,len(P)):
        for tail in pairings(P[1:i]+P[i+1:]):
            yield ((P[0],P[i]),)+tail

def graph_polynomial(V,E):
    # compute the graph polynomial coefficients by directly visiting all edge subsets
    poly=[0]*(len(E)+1)
    def walk(edge,comp,rank,sign):
        if edge==len(E):
            poly[rank]+=sign
            return
        x,y=E[edge]
        walk(edge+1,comp,rank,-sign)
        if comp[x]==comp[y]:
            walk(edge+1,comp,rank+1,sign)
        else:
            nxt=tuple(comp[x] if c==comp[y] else c for c in comp)
            walk(edge+1,nxt,rank,sign)
    walk(0,tuple(range(V)),0,1)
    return poly

def total_graph_poly(h,P,t):
    init=[v for v,k in enumerate((h,)+P) for _ in range(k)]
    N=len(init)
    counts=Counter()
    for word in product(range(1,N),repeat=t):
        edge=[]
        v=len(P)+1
        sockets=init[:]
        for j in word:
            edge.extend(((sockets[0],v),(sockets[j],v+1),(v,v+1)))
            sockets[0],sockets[j]=v,v+1
            v+=2
        for pairs in pairings(tuple(sockets)):
            poly=graph_polynomial(v,edge+list(pairs))
            counts.update(dict(enumerate(poly)))
    return counts

@lru_cache(None)
def T(q,h,P,t):
    P=tuple(sorted(k for k in P if k))
    if h==1 or 1 in P:return 0
    if t==0:
        parts=(h,)+P if h else P
        if not parts:return 1
        f,R=parts[0],parts[1:]
        ans=(f-1)*(q-1)*T(q,f-2,R,0)
        for i,k in enumerate(R):
            U=R[:i]+R[i+1:]
            ans+=k*(T(q,f+k-2,U,0)-T(q,f-1,U+(k-1,),0))
        return ans
    F=lambda h,P:T(q,h,P,t-1)
    ans=(h-1)*((q-3)*F(h,P)+F(2,P+(h-2,)))
    for i,k in enumerate(P):
        U=P[:i]+P[i+1:]
        ans+=k*(F(h+k,U)-F(h,P)-F(h+1,U+(k-1,))-F(k+1,U+(h-1,))+F(2,U+(h-1,k-1)))
    return ans
checked=graphs=0
for N in (2,4,6):
    for h in range(2,N+1):
        for P in partitions(N-h):
            for t in range(3):
                coeffs=total_graph_poly(h,P,t)
                deg=3*t+N//2
                for q in range(deg+1):
                    value=sum(a*q**k for k,a in coeffs.items())
                    assert value==T(q,h,P,t),(q,h,P,t,value,T(q,h,P,t))
                checked+=1
                graphs+=(N-1)**t*math.prod(range(1,N,2))
print('tested',checked,'state-round polynomial identities; graph words with pairings incl repeats',graphs)
