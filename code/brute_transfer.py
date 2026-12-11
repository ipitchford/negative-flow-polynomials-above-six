"""Independent check of the averaged-flow transfer (written from scratch, not from the bundle).

1. Builds every graph of the construction (word with replacement + perfect matching of sockets)
   for small socket counts N and rounds t, computes each flow polynomial exactly from the
   edge-subset definition Phi_G(q) = sum_A (-1)^{|E|-|A|} q^{|A|-|V|+c(A)}, and sums them.
2. Computes the same sum by a block-partition transfer whose coefficients are generated
   mechanically: every subset S of the three new colour equalities {x=r, y=s, r=s} is
   expanded with a union-find, weight (-1)^{3-|S|} q^{|S|-rank(S)}; the terminal sum
   pairs a socket of the SECOND block in sorted order (the bundle uses largest/smallest).
3. Compares the two as exact integer polynomials in q (coefficient lists).
Also checks the hard-coded transfer equation (trans) of the manuscript against the
mechanical expansion, for every state up to N=16.
Exits nonzero on any mismatch (no assert statements, so python -O cannot disable it).
"""
import sys
from itertools import product
from functools import lru_cache

def fail(msg):
    print("FAIL:", msg); sys.exit(1)

# ---------- polynomial helpers (integer coefficient lists, index = power of q) ----------
def padd(a, b):
    n = max(len(a), len(b)); r = [0]*n
    for i, x in enumerate(a): r[i] += x
    for i, x in enumerate(b): r[i] += x
    while len(r) > 1 and r[-1] == 0: r.pop()
    return r
def pscale(a, c, shift=0):
    return [0]*shift + [c*x for x in a] if any(a) else [0]
def pmulq_minus1(a, c):  # c*(q-1)*a
    return padd(pscale(a, c, 1), pscale(a, -c))

# ---------- brute force ----------
def flow_poly(nv, edges):
    """Exact flow polynomial from the subset definition; loops and multi-edges allowed."""
    m = len(edges)
    coeff = {}
    def find(par, x):
        while par[x] != x: x = par[x]
        return x
    # iterate subsets by DFS carrying union-find snapshots (small sizes only)
    def rec(i, par, comps, size):
        if i == m:
            exp = size - nv + comps
            sign = -1 if (m - size) % 2 else 1
            coeff[exp] = coeff.get(exp, 0) + sign
            return
        rec(i+1, par, comps, size)
        x, y = edges[i]
        rx, ry = find(par, x), find(par, y)
        if rx == ry:
            rec(i+1, par, comps, size+1)
        else:
            p2 = list(par); p2[rx] = ry
            rec(i+1, p2, comps-1, size+1)
    rec(0, list(range(nv)), nv, 0)
    top = max(coeff)
    out = [0]*(top+1)
    for e, c in coeff.items(): out[e] += c
    while len(out) > 1 and out[-1] == 0: out.pop()
    return out

def matchings(items):
    if not items:
        yield []
        return
    a = items[0]
    for i in range(1, len(items)):
        rest = items[1:i] + items[i+1:]
        for mm in matchings(rest):
            yield [(a, items[i])] + mm

def brute(h, P, t):
    sizes = (h,) + tuple(P)
    sock = []  # socket -> vertex; socket 0 is the hub
    for v, k in enumerate(sizes):
        sock += [v]*k
    N = len(sock)
    total = [0]
    for word in product(range(1, N), repeat=t):
        s = list(sock); nv = len(sizes); E = []
        for j in word:
            r, ss = nv, nv+1; nv += 2
            E += [(s[0], r), (s[j], ss), (r, ss)]
            s[0], s[j] = r, ss
        for mm in matchings(list(range(N))):
            G = E + [(s[a], s[b]) for a, b in mm]
            total = padd(total, flow_poly(nv, G))
    return total

# ---------- mechanical transfer ----------
def canon(h, parts):
    return (h, tuple(sorted(parts)))

@lru_cache(None)
def terminal(parts):
    parts = tuple(sorted(parts))
    if not parts: return (1,)
    if parts[0] == 1: return (0,)
    i = 1 if len(parts) > 1 else 0          # a socket of the second block
    k = parts[i]; rest = list(parts[:i] + parts[i+1:])
    res = [0]
    if k >= 2:  # partner in own block: K(c,c) = q-1
        nb = rest + ([k-2] if k > 2 else [])
        res = padd(res, pmulq_minus1(list(terminal(tuple(nb))), k-1))
    for j, l in enumerate(rest):
        other = rest[:j] + rest[j+1:]
        merged = other + ([k+l-2] if k+l-2 > 0 else [])
        sep = other + [x for x in (k-1, l-1) if x > 0]
        res = padd(res, pscale(list(terminal(tuple(merged))), l))
        res = padd(res, pscale(list(terminal(tuple(sep))), -l))
    return tuple(res)

def expand_round(h, parts):
    """Return dict new_state -> (coef of 1, coef of q) for one round, by subset expansion."""
    out = {}
    choices = [('X', h-1)] + [(j, parts[j]) for j in range(len(parts))]
    for Y, mult in choices:
        if mult == 0: continue
        for S in range(8):
            # nodes: 0=X class, 1=Y class (same as X if Y=='X'), 2=r, 3=s
            par = list(range(4))
            def f(x):
                while par[x] != x: x = par[x]
                return x
            if Y == 'X': par[1] = 0
            rank = 0
            for bit, (a, b) in enumerate([(0, 2), (1, 3), (2, 3)]):
                if S >> bit & 1:
                    ra, rb = f(a), f(b)
                    if ra != rb: par[ra] = rb; rank += 1
            nS = bin(S).count('1')
            sign = -1 if (3 - nS) % 2 else 1
            qpow = nS - rank
            cnt = {}
            if Y == 'X':
                cnt[f(0)] = cnt.get(f(0), 0) + h - 2
            else:
                cnt[f(0)] = cnt.get(f(0), 0) + h - 1
                cnt[f(1)] = cnt.get(f(1), 0) + parts[Y] - 1
            cnt[f(2)] = cnt.get(f(2), 0) + 1
            cnt[f(3)] = cnt.get(f(3), 0) + 1
            if any(v == 1 for v in cnt.values()): continue
            hub = cnt[f(2)]
            others = [v for c, v in cnt.items() if c != f(2) and v > 0]
            rest = [parts[j] for j in range(len(parts)) if Y == 'X' or j != Y]
            st = canon(hub, rest + others)
            a, b = out.get(st, (0, 0))
            out[st] = (a + (0 if qpow else sign*mult), b + (sign*mult if qpow else 0))
    return out

@lru_cache(None)
def A(h, parts, t):
    if t == 0:
        return terminal(tuple(sorted(parts + (h,))))
    res = [0]
    for (h2, p2), (c1, cq) in expand_round(h, parts).items():
        sub = list(A(h2, p2, t-1))
        res = padd(res, padd(pscale(sub, c1), pscale(sub, cq, 1)))
    return tuple(res)

# ---------- manuscript's hard-coded equation (trans), coefficients (const, q) ----------
def trans_coeffs(h, P):
    out = {}
    def add(c1, cq, hub, rest):
        if hub == 1 or 1 in rest: return
        st = canon(hub, [x for x in rest if x > 0])
        a, b = out.get(st, (0, 0)); out[st] = (a + c1, b + cq)
    P = list(P)
    add(-3*(h-1), (h-1), h, P)
    add(h-1, 0, 2, P + [h-2])
    for j, k in enumerate(P):
        R = P[:j] + P[j+1:]
        add(k, 0, h+k, R)
        add(-k, 0, h, R + [k])
        add(-k, 0, h+1, R + [k-1])
        add(-k, 0, k+1, R + [h-1])
        add(k, 0, 2, R + [h-1, k-1])
    return {s: v for s, v in out.items() if v != (0, 0)}

def partitions(n, lo=2):
    if n == 0: yield (); return
    for f in range(lo, n+1):
        for r in partitions(n-f, f): yield (f,) + r

def main():
    # (a) hard-coded transfer equals the mechanical expansion for all states, N <= 16
    nst = 0
    for N in range(2, 17, 2):
        for h in range(2, N+1):
            for P in partitions(N-h):
                m = {s: v for s, v in expand_round(h, P).items() if v != (0, 0)}
                if m != trans_coeffs(h, P): fail(f"transfer mismatch at {(h, P)}")
                nst += 1
    print(f"equation (trans) equals mechanical subset expansion at all {nst} states with N<=16")
    # (b) brute force
    cases = 0; graphs = 0
    plan = [(4, 3), (6, 3), (8, 2), (10, 1)]
    for N, tmax in plan:
        for h in range(2, N+1):
            for P in partitions(N-h):
                for t in range(tmax+1):
                    bf = brute(h, P, t)
                    tr = list(A(h, P, t))
                    if padd(bf, pscale(tr, -1)) != [0]:
                        fail(f"brute/transfer mismatch N={N} h={h} P={P} t={t}: {bf} vs {tr}")
                    cases += 1
                    n = 1
                    for o in range(1, N, 2): n *= o
                    graphs += (N-1)**t * n
        print(f"N={N}: brute force agrees for t<= {tmax}")
    print(f"brute-force agreement: {cases} (state, rounds) cases, {graphs} labelled word-pairing graphs")
    print("PASS")

if __name__ == "__main__":
    main()
