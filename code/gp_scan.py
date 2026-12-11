"""Scan generalised Petersen graphs G(m,k) (small frontier width) for intervals above 4 where
the flow polynomial is negative. Exact: polynomial by interpolation of exact DP values, roots isolated by Sturm."""
import sys
from fractions import Fraction
import petersen_sign as p

def isolate(P, a, b, tol):
    n = p.sturm_count(P, a, b)
    if n == 0: return []
    if b - a < tol: return [(a, b, n)]
    c = (a + b) / 2
    return isolate(P, a, c, tol) + isolate(P, c, b, tol)

def ev(P, x): return sum(c * x**i for i, c in enumerate(P))
maxw = int(sys.argv[1]) if len(sys.argv) > 1 else 9
for m in range(5, 27):
    for k in range(2, (m+1)//2):
        nv, E = p.gp_edges(m, k)
        info = p.best_order(nv, E)
        if info[0] > maxw: continue
        deg = len(E) - nv + 1
        xs = [Fraction(i) for i in range(1, deg+2)]
        P = p.lagrange_poly(xs, [p.flow_value(m, k, x, info) for x in xs])
        if any(c.denominator != 1 for c in P): print("FAIL", m, k); sys.exit(1)
        roots = isolate(P, Fraction(4), Fraction(8), Fraction(1, 10**5))
        neg = []
        for i in range(len(roots)-1):
            mid = (roots[i][1] + roots[i+1][0]) / 2
            if roots[i][1] <= roots[i+1][0] and ev(P, mid) < 0:
                neg.append((float(roots[i][1]), float(roots[i+1][0])))
        print(f"G({m},{k}) width {info[0]}: roots in (4,8]: {[(round(float(a),5), n) for a,b,n in roots]} negative intervals: {neg}", flush=True)
