"""hensel.py: Hensel lifting and elementary p-adic tools. Pure Python, exact integers.

Polynomials are integer lists, highest degree first: x^2 - 2 is [1, 0, -2].
"""
import sys
from fractions import Fraction
from math import inf, isqrt


def is_prime(n):
    return n > 1 and all(n % d for d in range(2, isqrt(n) + 1))


def v(x, p):
    """p-adic valuation of an int or Fraction; inf for 0."""
    if x == 0:
        return inf
    if isinstance(x, Fraction):
        return v(x.numerator, p) - v(x.denominator, p)
    k = 0
    while x % p == 0:
        x //= p
        k += 1
    return k


def ev(c, x):
    r = 0
    for k in c:
        r = r * x + k
    return r


def der(c):
    d = len(c) - 1
    return [k * (d - i) for i, k in enumerate(c[:-1])]


def digits(a, p, N):
    """First N base-p digits of a, least significant first."""
    return [(a // p**i) % p for i in range(N)]


# ---------- 1. Hensel lifting of a root (Newton form) ----------

def hensel_lift(c, p, a, N):
    """Lift a to a root of f mod p^N. Returns (root, trace).

    trace rows: (step, a_n, v(f(a_n)), v(f'(a_n))). Requires v(f(a)) > 2 v(f'(a)).
    On exit, v(f(a_n)) >= N + k certifies r = a_n (mod p^N) for the unique p-adic root r.
    """
    P, d1, a, trace = p**N, der(c), a % p**N, []
    for step in range(200):
        fa, fp = ev(c, a), ev(d1, a)
        if fp == 0:
            raise ValueError("f'(a) = 0: Hensel does not apply")
        e, k = v(fa, p), v(fp, p)
        trace.append((step, a, e, k))
        if e >= N + k:
            return a, trace
        if e <= 2 * k:
            raise ValueError(f"hypothesis fails: v(f(a)) = {e} <= 2 v(f'(a)) = {2 * k}")
        a = (a - (fa // p**k) * pow(fp // p**k, -1, P)) % P
    raise RuntimeError("no convergence")


def lifting_tree(c, p, J):
    """For j = 1..J: (j, #roots mod p^j, #roots certified by 2 v(f') < j)."""
    d1, rows = der(c), []
    for j in range(1, J + 1):
        m = p**j
        roots = [a for a in range(m) if ev(c, a) % m == 0]
        cert = [a for a in roots if ev(d1, a) != 0 and 2 * v(ev(d1, a), p) < j]
        rows.append((j, len(roots), len(cert)))
    return rows


# ---------- 2. Newton polygon ----------

def newton_polygon(c, p):
    """Returns (multiplicity of root 0, [(count, valuation), ...]) over an algebraic closure of Q_p."""
    d = len(c) - 1
    pts = [(i, v(c[d - i], p)) for i in range(d + 1) if c[d - i]]
    cross = lambda o, a, b: (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])
    H = []
    for q in pts:
        while len(H) > 1 and cross(H[-2], H[-1], q) <= 0:
            H.pop()
        H.append(q)
    segs = [(b[0] - a[0], Fraction(a[1] - b[1], b[0] - a[0])) for a, b in zip(H, H[1:])]
    return pts[0][0], segs


# ---------- 3. Local structure of Q_p ----------

def expansion(x, p, N):
    """x in Q nonzero -> (v, digits of the unit part, low to high)."""
    x = Fraction(x)
    k = v(x, p)
    u = x / Fraction(p) ** k
    return k, digits(u.numerator * pow(u.denominator, -1, p**N) % p**N, p, N)


def is_square(x, p):
    """Is the nonzero rational x a square in Q_p?"""
    x = Fraction(x)
    k = v(x, p)
    u = (x / Fraction(p) ** k)
    if k % 2:
        return False
    if p == 2:
        return u.numerator * pow(u.denominator, -1, 8) % 8 == 1
    return pow(u.numerator * pow(u.denominator, -1, p) % p, (p - 1) // 2, p) == 1


def teichmuller(a, p, N):
    """omega(a) mod p^N for a unit residue a: a^(p^(N-1)) mod p^N."""
    return pow(a, p ** (N - 1), p**N)


def lte(x, y, n, p):
    """(exact v_p(x^n - y^n), Lifting-the-Exponent prediction or None)."""
    exact, a = v(x**n - y**n, p), v(x - y, p)
    if x % p == 0 or y % p == 0:
        return exact, None
    if p == 2:
        return exact, (a if n % 2 else a + v(x + y, p) + v(n, p) - 1)
    return exact, (a + v(n, p) if (x - y) % p == 0 else None)


# ---------- 4. Hensel factorization (lifting coprime factors) ----------
# Internal polynomials are ascending coefficient lists.

def _trim(a):
    while a and a[-1] == 0:
        a.pop()
    return a


def _add(a, b, m):
    n = max(len(a), len(b))
    return _trim([((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)) % m for i in range(n)])


def _sub(a, b, m):
    return _add(a, [-x for x in b], m)


def _mul(a, b, m):
    r = [0] * (len(a) + len(b) - 1) if a and b else []
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] = (r[i + j] + x * y) % m
    return _trim(r)


def _divmod(a, b, m):
    a, q, inv = a[:], [0] * max(len(a) - len(b) + 1, 1), pow(b[-1], -1, m)
    while len(_trim(a)) >= len(b):
        s, f = len(a) - len(b), a[-1] * inv % m
        q[s] = f
        for i, x in enumerate(b):
            a[s + i] = (a[s + i] - f * x) % m
    return _trim(q), a


def _bezout(g, h, p):
    """s, t over F_p with s g + t h = 1."""
    r0, r1, s0, s1, t0, t1 = g[:], h[:], [1], [], [], [1]
    while r1:
        q, r = _divmod(r0, r1, p)
        r0, r1 = r1, r
        s0, s1 = s1, _sub(s0, _mul(q, s1, p), p)
        t0, t1 = t1, _sub(t0, _mul(q, t1, p), p)
    if len(r0) != 1:
        raise ValueError("g and h are not coprime mod p")
    k = pow(r0[0], -1, p)
    return [x * k % p for x in s0], [x * k % p for x in t0]


def hensel_factor(f, g, h, p, N):
    """Given f = g*h (mod p), g monic, gcd(g, h) = 1 mod p, return g', h' with f = g'*h' (mod p^N).

    Linear lifting: one p-adic digit of precision per step. g', h' are descending lists.
    """
    f, g, h = f[::-1], [x % p for x in g[::-1]], [x % p for x in h[::-1]]
    if g[-1] != 1:
        raise ValueError("g must be monic")
    s, t = _bezout(g, h, p)
    for k in range(1, N):
        m = p**k
        e = _sub(f, _mul(g, h, p * m), p * m)
        if any(x % m for x in e):
            raise ValueError("f != g*h mod p")
        e = [x // m for x in e]
        q, r = _divmod(_mul(t, e, p), g, p)
        dh = _add(_mul(s, e, p), _mul(q, h, p), p)
        g = _add(g, [m * x for x in r], p * m)
        h = _add(h, [m * x for x in dh], p * m)
    return g[::-1], h[::-1]


# ---------- command line ----------

def _poly(s):
    return [int(t) for t in s.replace(",", " ").split()]


def main(argv):
    cmds = "lift | tree | newton | expand | square | teich | lte | factor"
    if len(argv) < 2:
        return print(f"usage: python hensel.py [{cmds}] args\n  lift 'poly' p a N | tree 'poly' p J | newton 'poly' p\n"
                     "  expand n/d p N | square n/d p | teich a p N | lte x y n p | factor 'f' 'g' 'h' p N")
    c, a = argv[1], argv[2:]
    if c == "lift":
        r, tr = hensel_lift(_poly(a[0]), int(a[1]), int(a[2]), int(a[3]))
        for row in tr:
            print("step %d  a=%d  v(f)=%s  v(f')=%d" % (row[0], row[1], row[2], row[3]))
        print("root =", r, "mod", f"{a[1]}^{a[3]}")
    elif c == "tree":
        for j, n, k in lifting_tree(_poly(a[0]), int(a[1]), int(a[2])):
            print(f"j={j}  roots={n}  certified={k}")
    elif c == "newton":
        z, segs = newton_polygon(_poly(a[0]), int(a[1]))
        print("zero root multiplicity:", z)
        for n, val in segs:
            print(f"{n} root(s) of valuation {val}")
    elif c == "expand":
        print(expansion(Fraction(a[0]), int(a[1]), int(a[2])))
    elif c == "square":
        print(is_square(Fraction(a[0]), int(a[1])))
    elif c == "teich":
        print(teichmuller(int(a[0]), int(a[1]), int(a[2])))
    elif c == "lte":
        print(lte(*map(int, a)))
    elif c == "factor":
        print(hensel_factor(_poly(a[0]), _poly(a[1]), _poly(a[2]), int(a[3]), int(a[4])))
    else:
        print("commands:", cmds)


if __name__ == "__main__":
    main(sys.argv)
