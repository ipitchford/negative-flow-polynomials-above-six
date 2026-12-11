"""Exact flow-polynomial values of generalised Petersen graphs G(m,k) by a frontier
(Fortuin-Kasteleyn) dynamic programme:  Z(q,v) = sum_A q^{c(A)} v^{|A|},  and on v=-q,
Phi_G(q) = (-1)^{|E|} q^{-|V|} Z(q,-q).  Arithmetic is exact (Fractions); q is a rational.
Also returns the full polynomial by evaluating at the integers 1..deg+1 and interpolating exactly,
so the real roots above 4 can be isolated rigorously by Sturm sequences.
"""
import sys
from fractions import Fraction

def gp_edges(m, k):
    E = []
    for i in range(m):
        E.append((i, (i+1) % m))          # outer cycle u_i
        E.append((i, m+i))                # spoke
        E.append((m+i, m+(i+k) % m))      # inner edges v_i v_{i+k}
    return 2*m, E

def best_order(nv, E):
    adj = {x: set() for x in range(nv)}
    for a, b in E: adj[a].add(b); adj[b].add(a)
    best = None
    for start in range(nv):
        order = [start]; placed = {start}
        while len(order) < nv:
            # choose vertex minimising resulting frontier size
            def front(pl):
                return sum(1 for x in pl if adj[x] - pl)
            cand = sorted(set().union(*(adj[x] for x in placed)) - placed) or [min(set(range(nv)) - placed)]
            c = min(cand, key=lambda y: (front(placed | {y}), y))
            order.append(c); placed.add(c)
        width = 0; pl = set()
        for x in order:
            pl.add(x); width = max(width, sum(1 for y in pl if adj[y] - pl))
        if best is None or width < best[0]: best = (width, order)
    return best

def canon(part):
    # part: tuple of block labels for frontier vertices in a fixed order -> relabel first-occurrence
    m = {}; out = []
    for b in part:
        if b not in m: m[b] = len(m)
        out.append(m[b])
    return tuple(out)

def Z_value(nv, E, order, q, v):
    adj = {x: [] for x in range(nv)}
    for idx, (a, b) in enumerate(E): adj[a].append(idx); adj[b].append(idx)
    pos = {x: i for i, x in enumerate(order)}
    frontier = []                    # list of vertices
    states = {(): Fraction(1)}       # tuple of block labels aligned with frontier
    done = set()
    for x in order:
        frontier.append(x)
        states = {s + (max(s, default=-1) + 1,): w for s, w in states.items()}
        # edges from x to earlier vertices
        for idx in adj[x]:
            a, b = E[idx]; y = b if a == x else a
            if pos[y] > pos[x] or idx in done: continue
            if y == x: continue
            done.add(idx)
            ix, iy = frontier.index(x), frontier.index(y)
            new = {}
            for s, w in states.items():
                new[s] = new.get(s, 0) + w                     # edge absent
                bx, by = s[ix], s[iy]
                t = canon(tuple(bx if c == by else c for c in s))
                new[t] = new.get(t, 0) + w * v                 # edge present
            states = new
        # retire vertices whose edges are all processed
        for y in list(frontier):
            if all(i in done for i in adj[y]):
                iy = frontier.index(y)
                new = {}
                for s, w in states.items():
                    b = s[iy]; rest = s[:iy] + s[iy+1:]
                    ww = w * q if b not in rest else w            # component closes
                    t = canon(rest)
                    new[t] = new.get(t, 0) + ww
                states = new; frontier.pop(iy)
    assert frontier == [] and list(states) == [()]
    return states[()]

def flow_value(m, k, q, order_info=None):
    nv, E = gp_edges(m, k)
    width, order = order_info or best_order(nv, E)
    Z = Z_value(nv, E, order, Fraction(q), -Fraction(q))
    return (-1)**len(E) * Z / Fraction(q)**nv

def lagrange_poly(xs, ys):
    n = len(xs); coeffs = [Fraction(0)]*n
    for i in range(n):
        num = [Fraction(1)]; den = Fraction(1)
        for j in range(n):
            if j == i: continue
            num = [Fraction(0)] + num
            for d in range(len(num)-1): num[d] -= xs[j]*num[d+1]
            den *= (xs[i]-xs[j])
        for d in range(n): coeffs[d] += ys[i]*num[d]/den
    return coeffs

def sturm_count(p, a, b):
    """number of distinct real roots of p in (a,b], p as coefficient list (low->high), exact; b=None means +infinity."""
    def deriv(c): return [i*c[i] for i in range(1, len(c))]
    def trim(c):
        c = list(c)
        while len(c) > 1 and c[-1] == 0: c.pop()
        return c
    def rem(a_, b_):
        a_ = trim(a_); b_ = trim(b_)
        while len(a_) >= len(b_) and any(a_):
            f = a_[-1]/b_[-1]; sh = len(a_)-len(b_)
            for i in range(len(b_)): a_[i+sh] -= f*b_[i]
            a_ = trim(a_[:-1]) if a_[-1] == 0 else trim(a_)
        return a_
    seq = [trim(p), trim(deriv(p))]
    while any(seq[-1]) and len(seq[-1]) > 1:
        r = rem(seq[-2], seq[-1]); seq.append([-x for x in r])
        if not any(seq[-1]): seq.pop(); break
    def ev(c, x): return sum(ci * x**i for i, ci in enumerate(c))
    def var(x):
        # x = None means +infinity: the sign of each Sturm polynomial is the sign of its leading coefficient
        s = [c[-1] if x is None else ev(c, x) for c in seq]; s = [t for t in s if t != 0]
        return sum(1 for i in range(1, len(s)) if (s[i] > 0) != (s[i-1] > 0))
    sturm_count.squarefree = len(seq[-1]) == 1 and seq[-1][0] != 0   # gcd(p, p') constant: all roots simple
    return var(a) - var(b)

if __name__ == "__main__":
    m, k = int(sys.argv[1]), int(sys.argv[2])
    nv, E = gp_edges(m, k)
    info = best_order(nv, E)
    print(f"G({m},{k}): {nv} vertices, {len(E)} edges, frontier width {info[0]}")
    deg = len(E) - nv + 1
    xs = [Fraction(i) for i in range(1, deg+2)]
    ys = [flow_value(m, k, x, info) for x in xs]
    poly = lagrange_poly(xs, ys)
    if any(c.denominator != 1 for c in poly): print("FAIL nonintegral coefficient"); sys.exit(1)
    poly = [int(c) for c in poly]
    print("flow polynomial coefficients (q^0..q^deg):", poly)
    # consistency: DP values at further integers, and with a different vertex order, match the polynomial
    alt = (None, list(reversed(info[1])))
    for x in [deg+2, deg+5, 2*deg+3]:
        val = sum(c * x**i for i, c in enumerate(poly))
        if flow_value(m, k, x, info) != val or flow_value(m, k, x, (0, alt[1])) != val:
            print("FAIL consistency at", x); sys.exit(1)
    print("polynomial confirmed at 3 further integers, with two vertex orders")
    P = [Fraction(c) for c in poly]
    F = Fraction
    intervals = [(F(4), None), (F(4), F(40252, 10000)), (F(40252, 10000), F(40253, 10000)), (F(40253, 10000), F(42331, 10000)),
                 (F(42331, 10000), F(42332, 10000)), (F(42332, 10000), F(5)), (F(5), None)]
    counts = []
    for a, b in intervals:
        n = sturm_count(P, a, b); counts.append(n)
        print(f"distinct real roots in ({a},{'infinity' if b is None else b}]: {n}")
    print("Sturm chain ends in a nonzero constant (all roots simple):", sturm_count.squarefree)
    points = [F(4), F(40252, 10000), F(40253, 10000), F(41, 10), F(42331, 10000), F(42332, 10000), F(43, 10)]
    signs = []
    for x in points:
        val = sum(c * x**i for i, c in enumerate(poly))
        signs.append('+' if val > 0 else '-' if val < 0 else '0')
        print(f"Phi({x}) sign {signs[-1]}  ~ {float(val):.6g}")
    if (m, k) == (16, 6):   # the statements used in the paper (Theorem 6)
        if counts != [2, 0, 1, 0, 1, 0, 0] or not sturm_count.squarefree or signs != list('++---++'):
            print("FAIL: G(16,6) root counts or signs differ from the stated theorem"); sys.exit(1)
    if m == 5 and k == 2 and poly != [240, -620, 624, -325, 95, -15, 1]:
        print("FAIL: Petersen polynomial"); sys.exit(1)
    print("PASS")
