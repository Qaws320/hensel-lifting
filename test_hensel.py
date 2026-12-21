from fractions import Fraction
from hensel import *


def test_sqrt2_mod_7():
    r, tr = hensel_lift([1, 0, -2], 7, 3, 20)
    assert (r * r - 2) % 7**20 == 0 and r % 7 == 3
    assert len(tr) == 6  # precision doubles: 1, 2, 4, 8, 16, 20


def test_sqrt17_2adic():
    r, _ = hensel_lift([1, 0, -17], 2, 1, 10)
    assert (r * r - 17) % 2**10 == 0


def test_hypothesis_failure():
    try:
        hensel_lift([1, 0, -17], 2, 0, 5)
    except ValueError:
        return
    raise AssertionError("expected failure")


def test_tree_x2_minus_17_at_2():
    rows = lifting_tree([1, 0, -17], 2, 6)
    assert rows[0] == (1, 1, 0) and rows[2] == (3, 4, 4)


def test_newton_polygon():
    # x^2 - p has two roots of valuation 1/2 for p = 3
    assert newton_polygon([1, 0, -3], 3) == (0, [(2, Fraction(1, 2))])
    # x^2 - 9x + 18 = (x-3)(x-6): both roots of 3-adic valuation 1
    assert newton_polygon([1, -9, 18], 3) == (0, [(2, 1)])


def test_expansion_and_squares():
    assert expansion(Fraction(1, 3), 5, 4) == (0, [2, 3, 1, 3])  # 1/3 = ...3132 in Z_5
    assert is_square(2, 7) and not is_square(3, 7)
    assert is_square(17, 2) and not is_square(3, 2) and not is_square(7, 7)


def test_teichmuller():
    w = teichmuller(3, 7, 10)
    assert w % 7 == 3 and pow(w, 6, 7**10) == 1


def test_lte():
    assert lte(8, 1, 42, 7) == (2, 2)
    assert lte(3, 1, 4, 2) == (4, 4)
    e, f = lte(5, 1, 10, 2)
    assert e == f


def test_hensel_factor():
    g, h = hensel_factor([1, 0, -2], [1, -3], [1, 3], 7, 8)
    f = [1, 0, -2]
    prod = [0] * 3
    for i, x in enumerate(g):
        for j, y in enumerate(h):
            prod[i + j] += x * y
    assert all((p - q) % 7**8 == 0 for p, q in zip(prod, f))
    r, _ = hensel_lift(f, 7, 3, 8)
    assert (g[1] + r) % 7**8 == 0  # g = x - r
