"""Verify a claimed exact integer X (read from a log) against residues computed independently by modular_crt.

Proof logic (Chinese remainder theorem): let Y be the integer that modular_crt computes, P the product of the
distinct primes p with recorded residues r_p = Y mod p, and B an integer with |Y| <= B. If X = r_p (mod p) for
every p and P > |X| + B, then P divides X - Y and |X - Y| < P, so X = Y.

B is computed here in exact integer arithmetic from the header written by modular_crt:
    Y = e^T M^t C,  |Y| <= ||M||_inf^t * max|C|,  max|C| <= (N-1)!! * max(|Q-D|, 2D)^(N/2),
because the terminal recursion with n sockets has absolute coefficient sum at most (n-1) * max(|Q-D|, 2D).
Exits non-zero unless every check passes (no assert statements).
Usage: crt_verify.py LOG KEY RESIDUES
"""
import sys
sys.set_int_max_str_digits(100000)

def fail(msg):
    print("FAIL:", msg); sys.exit(1)

def is_prime(n):
    if n < 2: return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0: return n == p
    d, s = n - 1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2, 3, 5, 7, 11, 13, 17):          # deterministic for n < 3.4e14
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True

log, key, res = sys.argv[1], sys.argv[2], sys.argv[3]
X = None
for line in open(log):
    if line.startswith(key + ' '):
        X = int(line.split()[-1])
if X is None: fail("no value in log")
lines = open(res).read().splitlines()
h1 = lines[0].split(); h2 = lines[1].split()
N, Q, D, t = (int(h1[h1.index(k) + 1]) for k in ("N", "Q", "D", "t"))
norm = int(h2[h2.index("max_row_l1") + 1])
m = max(abs(Q - D), 2 * D)
dfact = 1
for k in range(1, N, 2): dfact *= k
B = norm ** t * dfact * m ** (N // 2)
primes, P = set(), 1
for l in lines:
    if l.startswith('p '):
        _, p, _, r = l.split(); p = int(p); r = int(r)
        if p in primes: fail(f"repeated modulus {p}")
        if not is_prime(p): fail(f"{p} is not prime")
        if not 0 <= r < p: fail(f"residue out of range at p={p}")
        if X % p != r: fail(f"residue mismatch at p={p}")
        primes.add(p); P *= p
if P <= abs(X) + B:
    fail(f"product of primes ({P.bit_length()} bits) does not exceed |X| + B ({(abs(X) + B).bit_length()} bits)")
print(f"{log}: X has {X.bit_length()} bits, sign {'-' if X < 0 else '+'}; {len(primes)} distinct primes agree; "
      f"P has {P.bit_length()} bits > |X| + B ({(abs(X) + B).bit_length()} bits): EXACT EQUALITY PROVED (CRT)")
