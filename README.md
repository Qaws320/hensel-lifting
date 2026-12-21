# Hensel Lifting and p-adic Toolkit

A small Python library for Hensel lifting. It lifts roots and two-factor factorizations from mod `p` to the p-adic integers, and adds a few related tools: Newton polygons, p-adic expansions, Teichmüller lifts, square tests and Lifting the Exponent.

The code is about 250 lines and uses only the standard library. This document is the theory behind it, with the algorithms stated precisely enough to check the code against.

## Contents

1. [Quick start](#1-quick-start)
2. [Background](#2-background)
3. [Hensel's lemma](#3-hensels-lemma)
4. [What the code does](#4-what-the-code-does)
5. [Worked examples](#5-worked-examples)
6. [Related results](#6-related-results)
7. [Limitations](#7-limitations)
8. [Testing and contributing](#8-testing-and-contributing)
9. [References](#9-references)
10. [License](#10-license)

## 1. Quick start

Requires Python 3.8+ (for `pow(a, -1, m)`).

```bash
python hensel.py lift "1 0 -2" 7 3 20     # lift sqrt(2) from 3 mod 7 to 7^20
python hensel.py tree "1 0 -17" 2 5       # roots mod 2^j and which are certified
python hensel.py newton "1 0 -3" 3        # Newton polygon of x^2 - 3 at p = 3
python hensel.py expand -3/28 7 8         # valuation and digits of -3/28 in Q_7
python hensel.py square 17 2              # is 17 a square in Q_2?
python hensel.py teich 3 7 8              # Teichmüller lift of 3 mod 7^8
python hensel.py lte 8 1 42 7             # v_7(8^42 - 1) against the LTE formula
python hensel.py factor "1 0 -2" "1 -3" "1 3" 7 4
```

Polynomials are integer lists, **highest degree first**. `x^2 - 2` is `1 0 -2`. From Python:

```python
from hensel import hensel_lift
root, trace = hensel_lift([1, 0, -2], p=7, a=3, N=20)
```

## 2. Background

**Valuation and absolute value.** Fix a prime `p`. For a nonzero integer `n`, `v_p(n)` is the exponent of the largest power of `p` dividing `n`, extended to `Q` by `v_p(a/b) = v_p(a) - v_p(b)` and `v_p(0) = +inf`. The p-adic absolute value is `|x|_p = p^(-v_p(x))`. It satisfies the strong triangle inequality `|x+y|_p <= max(|x|_p, |y|_p)`, with equality when the two absolute values differ. By Ostrowski's theorem, every nontrivial absolute value on `Q` is equivalent to the usual one or to some `|.|_p`.

**The p-adic numbers.** `Q_p` is the completion of `Q` under `|.|_p`. Its valuation ring is `Z_p = { x : |x|_p <= 1 }`, which can also be described as the inverse limit of `Z/p^n Z`. Every element of `Z_p` has a unique expansion `x = d_0 + d_1 p + d_2 p^2 + ...` with digits `0 <= d_i < p`. An element of `Q_p` is `p^v * u` with `u` a unit, that is, `u` is in `Z_p` and `u mod p != 0`. Units are exactly the invertible elements of `Z_p`.

**Why completeness matters.** A sequence `(a_n)` in `Q_p` converges if and only if `v_p(a_{n+1} - a_n) -> infinity`. This is far weaker than the real-number condition, and it is what makes Hensel's method so clean: Newton iteration produces a sequence whose consecutive differences become p-adically small, so it converges with no further estimates.

## 3. Hensel's lemma

Throughout, `f` is a polynomial with coefficients in `Z_p`, and `f'` is its derivative.

### Theorem 1 (Newton form)

Let `a` be in `Z_p` with `v(f(a)) > 2 v(f'(a))`. Then there is a unique `r` in `Z_p` with `f(r) = 0` and `v(r - a) > v(f'(a))`. Moreover, the sequence

```
a_0 = a,    a_{n+1} = a_n - f(a_n) / f'(a_n)
```

is well defined, converges to `r`, and satisfies `v(f'(a_n)) = k := v(f'(a))` for all `n`, with

```
v(f(a_{n+1})) - 2k  >=  2 ( v(f(a_n)) - 2k ).
```

The quantity `e_n = v(f(a_n)) - 2k` is the **excess**. It at least doubles at each step, so the number of correct digits roughly doubles. This is quadratic convergence, as in the real case. Throughout, `v(r - a_n) >= v(f(a_n)) - k`.

**Proof sketch.** Set `t = f(a)/f'(a)`. Then `v(t) = v(f(a)) - k > k >= 0`, so `t` is in `Z_p` and `a_1 = a - t` is in `Z_p`. Taylor expansion over `Z_p` gives `f(a - t) = f(a) - t f'(a) + t^2 g = t^2 g` for some `g` in `Z_p`, so `v(f(a_1)) >= 2 v(t) = 2( v(f(a)) - k )`, which is the excess inequality. Also `f'(a - t) = f'(a) - t h` for some `h` in `Z_p`, and `v(t h) >= v(t) > k`, so by the strong triangle inequality `v(f'(a_1)) = k`. The hypotheses therefore hold again at `a_1`, and induction gives the whole sequence. Since `v(a_{n+1} - a_n) = v(f(a_n)) - k -> infinity`, the sequence is Cauchy, hence converges to some `r`, and `f(r) = 0` by continuity. For uniqueness, suppose `r != r'` are both roots within distance `> k` of `a`. Then `0 = f(r') - f(r) = (r' - r)( f'(r) + (r' - r) s )` with `s` in `Z_p`, and `v(f'(r)) = k` while `v((r'-r) s) > k`, so the bracket is nonzero, a contradiction. `QED`

### Corollary (the classical simple-root form)

If `f(a) = 0 mod p` and `f'(a) != 0 mod p`, then `k = 0` and the hypothesis reads `v(f(a)) >= 1`. So **every simple root mod `p` lifts to a unique root in `Z_p`**.

### Theorem 2 (factorization form)

Let `f` be in `Z_p[x]` and suppose `f = g_0 h_0 (mod p)` where `g_0` is monic and `g_0, h_0` are coprime in `F_p[x]`. Then there are `g, h` in `Z_p[x]` with `f = g h`, `g` monic, `g = g_0` and `h = h_0` mod `p`, unique with these properties. If `f` is monic, so is `h`.

Theorem 1 is the case `g_0 = x - a_0`: coprimality with `h_0` is exactly `f'(a_0) != 0 mod p`.

**Algorithm (linear lifting).** Compute `s, t` in `F_p[x]` with `s g_0 + t h_0 = 1`. Given `f = g h (mod p^k)`, put `e = (f - g h)/p^k mod p`. Divide `t e = q g_0 + r` with `deg r < deg g_0`. Then `g <- g + p^k r` and `h <- h + p^k (s e + q h_0)` satisfy `f = g h (mod p^{k+1})`. Each step gains one digit. A quadratic ("Newton") version doubles the precision per step and is standard in computer algebra (von zur Gathen and Gerhard, Ch. 15; Zassenhaus 1969). It is not implemented here, to keep the code short.

### Where Hensel fails and what replaces it

When `v(f'(a))` is positive, the hypothesis `v(f(a)) > 2 v(f'(a))` can fail even though `f(a) = 0 mod p`. Examples:

- `x^2 - 17` at `p = 2`: `f'(x) = 2x` is never a unit, so no residue mod `2` is certified. A root mod `8` is needed before `v(f(a)) = 3 > 2 v(f'(a)) = 2`. This is the famous "odd `u` is a square in `Z_2` iff `u = 1 mod 8`" criterion.
- Multiple roots mod `p`, such as `x^2` at `p` or `(x-1)^2 - p`, require a Newton polygon or a change of variables.

`lifting_tree` makes the first case visible: it prints the number of roots mod `p^j` against the number that satisfy `2 v(f'(a)) < j`.

## 4. What the code does

| Function | Purpose | Notes |
|---|---|---|
| `hensel_lift(c, p, a, N)` | Newton-form lift to a root mod `p^N` | Returns the root and a trace of `(step, a_n, v(f(a_n)), v(f'(a_n)))`. Raises `ValueError` if the hypothesis fails. |
| `lifting_tree(c, p, J)` | Roots mod `p^j` and how many are certified | Brute force over residues; intended for small `p^J`. |
| `newton_polygon(c, p)` | Valuations of roots over `Q_p-bar` | See Section 6. |
| `expansion(x, p, N)` | Valuation and unit digits of a rational | Digits are least significant first. |
| `is_square(x, p)` | Is `x` a square in `Q_p`? | Even valuation, and unit part a QR mod `p` (odd `p`) or `1 mod 8` (`p = 2`). |
| `teichmuller(a, p, N)` | `omega(a) mod p^N` | Computed as `a^(p^(N-1)) mod p^N`. |
| `lte(x, y, n, p)` | Exact `v_p(x^n - y^n)` and the LTE prediction | Returns `None` for the prediction when the hypotheses fail. |
| `hensel_factor(f, g, h, p, N)` | Linear lifting of a coprime factorization | Requires `g` monic and `gcd(g, h) = 1` mod `p`. |

**Exactness.** Everything is exact integer arithmetic. `hensel_lift` evaluates `f` and `f'` at an integer representative of `a_n`, computes `f(a_n)/p^k` as an exact integer quotient, and inverts the unit part of `f'` modulo `p^N`. The stopping test `v(f(a_n)) >= N + k` guarantees that the output agrees with the true root `r` modulo `p^N`: the bound `v(r - a_n) >= v(f(a_n)) - k` gives `v(r - a_n) >= N`.

**Cost.** For a simple root (`k = 0`), reaching precision `N` takes about `ceil(log_2 N)` steps. Each step evaluates two polynomials of degree `d` on integers of size about `N log p` bits.

## 5. Worked examples

All outputs below are from the shipped code.

**Square root of 2 in Z_7.** Since `3^2 = 9 = 2 mod 7`, start at `a_0 = 3`:

```
$ python hensel.py lift "1 0 -2" 7 3 20
step 0  a=3  v(f)=1  v(f')=0
step 1  a=13298711049602002  v(f)=2  v(f')=0
step 2  a=42918567478261002  v(f)=4  v(f')=0
step 3  a=10710066517690543  v(f)=8  v(f')=0
step 4  a=39789429661618633  v(f)=16  v(f')=0
step 5  a=75182500718243698  v(f)=20  v(f')=0
root = 75182500718243698 mod 7^20
```

The valuations 1, 2, 4, 8, 16 exhibit the doubling of Theorem 1. Digit-by-digit lifting would need about 19 steps.

**Square root of 17 in Z_2.** The tree shows that nothing is certified until `j = 3`:

```
$ python hensel.py tree "1 0 -17" 2 5
j=1  roots=1  certified=0
j=2  roots=2  certified=0
j=3  roots=4  certified=4
j=4  roots=4  certified=4
j=5  roots=4  certified=4
```

Starting at `a = 1` works because `v(1 - 17) = 4 > 2`. Starting at `a = 0` raises an error.

**Factor lifting.** `x^2 - 2 = (x - 3)(x + 3) mod 7`, and the factors are coprime. Lifting to `7^4` gives `x + 235` and `x + 2166`, so `r = 2166 mod 2401`, the same root that `hensel_lift` finds.

**Newton polygon.** `x^2 - 3` at `p = 3` gives one segment with two roots of valuation `1/2`, so the roots live in a ramified quadratic extension.

**p-adic expansion.** `-3/28` in `Q_7` has valuation `-1` and unit digits `1, 5, 1, 5, ...` (low to high).

## 6. Related results

**Newton polygons.** Let `f = sum a_i x^i` in `Q_p[x]`. Take the lower convex hull of `{ (i, v(a_i)) : a_i != 0 }`. For each segment of slope `s` and horizontal length `l`, `f` has exactly `l` roots (with multiplicity) of valuation `-s` in an algebraic closure of `Q_p`. If the polygon has a segment with non-integer valuation, those roots are not in `Q_p`. A zero root contributes the initial horizontal offset. The reported pairs are `(count, valuation)`. See Koblitz, Ch. IV, and Cassels, Ch. 6.

**Squares.** Let `u` be a unit. For odd `p`, apply Theorem 1 to `x^2 - u`: `f'(a) = 2a` is a unit, so `u` is a square in `Z_p` iff it is a quadratic residue mod `p`. For `p = 2`, `f'(a) = 2a` has valuation 1, so the hypothesis needs `v(a^2 - u) >= 3`, and `u` is a square iff `u = 1 mod 8`. A general nonzero `x = p^v u` is a square iff `v` is even and `u` is.

**Teichmüller representatives.** If `a` is a unit, then `a^(p^(n+1)) = a^(p^n) mod p^(n+1)`, so `omega(a) = lim a^(p^n)` exists. It is the unique root of `x^(p-1) = 1` congruent to `a` mod `p`. (Apply Theorem 1 to `x^(p-1) - 1`, whose derivative `(p-1) x^(p-2)` is a unit at each root mod `p`.) Hence `Q_p` contains the `(p-1)`-th roots of unity, and `Z_p^* = mu_{p-1} x (1 + pZ_p)`.

**Lifting the Exponent (LTE).** Let `x, y` be integers with `p` not dividing `xy`.

- `p` odd and `p | x - y`: `v_p(x^n - y^n) = v_p(x - y) + v_p(n)`.
- `p = 2`, `n` odd: `v_2(x^n - y^n) = v_2(x - y)`.
- `p = 2`, `n` even, `x, y` odd: `v_2(x^n - y^n) = v_2(x - y) + v_2(x + y) + v_2(n) - 1`.

`lte` computes both sides, so you can check the identity experimentally and see where the hypotheses are needed.

## 7. Limitations

- **Single variable, single prime, integer coefficients.** Coefficients in `Z_p` known only to finite precision are not supported. There is no interval or precision tracking beyond the `p^N` modulus.
- **Simple-root hypothesis.** `hensel_lift` refuses starting points where `v(f(a)) <= 2 v(f'(a))`. It does not search for deeper starting residues. `lifting_tree` helps you choose.
- **Repeated roots** and roots in ramified or unramified extensions of `Q_p` are out of scope. Newton polygons only tell you their valuations.
- **Factorization** is linear (one digit per step), for two factors. Multi-factor and quadratic lifting are straightforward extensions.
- **Speed.** `lifting_tree` is brute force and exponential in `J`.

## 8. Testing and contributing

```bash
pip install pytest
pytest -q
```

Nine tests cover each function against hand-checked values (for example, the `7`-adic square root of `2`, the `2`-adic tree of `x^2 - 17`, and consistency between `hensel_factor` and `hensel_lift`).

Corrections are welcome. For a mathematical issue, please cite a reference or give a short proof. For a bug, include the polynomial, prime and arguments that fail.

## 9. References

1. K. Hensel, *Über eine neue Begründung der Theorie der algebraischen Zahlen*, Jahresbericht der Deutschen Mathematiker-Vereinigung 6 (1897).
2. F. Q. Gouvêa, *p-adic Numbers: An Introduction*, Springer Universitext.
3. N. Koblitz, *p-adic Numbers, p-adic Analysis, and Zeta-Functions*, Graduate Texts in Mathematics 58, Springer.
4. J.-P. Serre, *A Course in Arithmetic*, Graduate Texts in Mathematics 7, Springer, Chapter II.
5. J. W. S. Cassels, *Local Fields*, London Mathematical Society Student Texts 3, Cambridge University Press.
6. A. M. Robert, *A Course in p-adic Analysis*, Graduate Texts in Mathematics 198, Springer.
7. J. Neukirch, *Algebraic Number Theory*, Springer, Chapter II.
8. D. Eisenbud, *Commutative Algebra with a View Toward Algebraic Geometry*, Graduate Texts in Mathematics 150, Springer, Chapter 7.
9. H. Zassenhaus, *On Hensel factorization, I*, Journal of Number Theory 1 (1969).
10. J. von zur Gathen and J. Gerhard, *Modern Computer Algebra*, Cambridge University Press, Chapter 15.

## 10. License

MIT License for the code (see `LICENSE`; replace the placeholder name with your username). This README may be reused under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
