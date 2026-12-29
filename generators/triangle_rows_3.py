#!/usr/bin/env python3
"""Exact rows of 20 more OEIS triangles, for b-file proposals (batch 3).

Usage: triangle_rows_3.py --entry A108267 --max-n 8

Prints the flattened rows, from the first row of the entry up to the row with index
--max-n (the row index n of the entry itself), as one comma-separated line.  Each
function below is named after its A-number, returns a list of rows (lists of Python
integers), and states in its docstring the formula or definition that it implements.
Standard library only; all arithmetic is exact.
"""
import argparse
from fractions import Fraction
from math import comb, factorial, lcm


def _binom(n, k):
    """Binomial coefficient, zero outside 0 <= k <= n (also for negative arguments)."""
    if n < 0 or k < 0 or k > n:
        return 0
    return comb(n, k)


def _exact(fraction):
    """Convert a Fraction to int, asserting that it is an integer."""
    fraction = Fraction(fraction)
    assert fraction.denominator == 1, "value is not an integer"
    return fraction.numerator


def _poly_mul(a, b):
    """Product of two coefficient lists (ascending powers)."""
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return out


def _poly_add(a, b):
    """Sum of two coefficient lists (ascending powers)."""
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)]


def _poly_scale(a, c):
    """Multiply a coefficient list by the scalar c."""
    return [c * x for x in a]


def _pad(a, length):
    """Pad a coefficient list with zeros to the given length (asserting nothing is cut off)."""
    assert all(c == 0 for c in a[length:])
    return list(a[:length]) + [0] * (length - len(a))


def _series_inverse(a, order):
    """Coefficients 0..order of 1/a(x) for a power series a with a[0] invertible (exact)."""
    a = [Fraction(c) for c in a] + [Fraction(0)] * max(0, order + 1 - len(a))
    inv = [1 / a[0]]
    for n in range(1, order + 1):
        inv.append(-sum(a[j] * inv[n - j] for j in range(1, n + 1)) / a[0])
    return inv


def _stirling2_table(size):
    """Table s[n][k] of Stirling numbers of the second kind, n, k <= size."""
    s = [[0] * (size + 1) for _ in range(size + 1)]
    s[0][0] = 1
    for n in range(1, size + 1):
        for k in range(1, n + 1):
            s[n][k] = s[n - 1][k - 1] + k * s[n - 1][k]
    return s


def A163940(max_n):
    """Triangle related to the divergent series Sum (-1)^(k+1) k^m k!; rows n >= 0, k = 0..n.

    Uses the entry's column generating functions: the p-th right hand column (p >= 1) has
    g.f. Gf(p, x) = 1/((1-(p-1)x)^2 Prod_{j=1..p-2} (1-jx)), Gf(1, x) = 1, and
    T(p+q-1, q) = [x^q] Gf(p, x) (as in the entry's first Maple program), so
    T(n, k) = [x^k] Gf(n-k+1, x).
    """
    columns = {1: [1] + [0] * max_n}
    for p in range(2, max_n + 2):
        length = max_n - p + 2  # q = 0..max_n-p+1
        series = [1] + [0] * (length - 1)
        for a in list(range(1, p - 1)) + [p - 1, p - 1]:
            for i in range(1, length):  # multiply by 1/(1 - a x) in place
                series[i] += a * series[i - 1]
        columns[p] = series
    return [[columns[n - k + 1][k] for k in range(n + 1)] for n in range(max_n + 1)]


def _jacobi_egf(order):
    """n! [u^n] of sn, cn, dn (n <= order) as integer coefficient lists in m = k^2.

    Taylor coefficients from the defining system sn' = cn dn, cn' = -sn dn, dn' = -m sn cn with
    sn(0) = 0, cn(0) = dn(0) = 1; sn has only odd and cn, dn only even powers of u.
    """
    s, c, d = [[0]], [[1]], [[1]]
    for n in range(order):
        if n % 2 == 0:  # next index is odd: only sn is nonzero
            acc = [0]
            for j in range(0, n + 1, 2):
                acc = _poly_add(acc, _poly_scale(_poly_mul(c[j], d[n - j]), comb(n, j)))
            s.append(acc)
            c.append([0])
            d.append([0])
        else:  # next index is even: only cn and dn are nonzero
            acc_c, acc_d = [0], [0]
            for j in range(1, n + 1, 2):
                acc_c = _poly_add(acc_c, _poly_scale(_poly_mul(s[j], d[n - j]), -comb(n, j)))
                acc_d = _poly_add(acc_d, _poly_scale(_poly_mul(s[j], c[n - j]), -comb(n, j)))
            s.append([0])
            c.append(acc_c)
            d.append([0] + acc_d)  # times m
    return s, c, d


def A060628(max_n):
    """Coefficients of the expansion of sn(u, k) in powers of u and k; rows n >= 0, k = 0..n.

    Uses the name and the entry's formula Sum_{n,k} (-1)^n T(n, k) y^(2k) u^(2n+1)/(2n+1)! = sn(u, y):
    row n is (-1)^n (2n+1)! [u^(2n+1)] sn(u, y) as a polynomial in m = y^2, with the Taylor
    coefficients of sn computed from the system sn' = cn dn, cn' = -sn dn, dn' = -m sn cn,
    sn(0) = 0, cn(0) = dn(0) = 1.
    """
    s, _, _ = _jacobi_egf(2 * max_n + 1)
    return [[(-1) ** n * x for x in _pad(s[2 * n + 1], n + 1)] for n in range(max_n + 1)]


def A144089(max_n):
    """Partial bijections of [n] of height k without fixed points; rows n >= 0, k = 0..n.

    Uses the entry's formula T(n, k) = n!/(n-k)! Sum_{m=0..k} (-1)^m/m! binomial(n-m, k-m).
    """
    return [[_exact(sum(Fraction((-1) ** m * factorial(n) * comb(n - m, k - m), factorial(n - k) * factorial(m))
                        for m in range(k + 1))) for k in range(n + 1)] for n in range(max_n + 1)]


def A055105(max_n):
    """Generators of noncommutative symmetric polynomials (irreducible set partitions); rows n >= 1, k = 1..n.

    Uses the entry's formula: with B_k(q) = 1 + Sum_{n>=1} Sum_{i=1..k} S2(n, i) q^n (B_0 = 1, as in
    the entry's Maple program), the k-th column has g.f. A_k(q) = 1/B_(k-1)(q) - 1/B_k(q).
    """
    s2 = _stirling2_table(max_n)
    inverses = []
    for k in range(max_n + 1):
        b = [1] + [sum(s2[n][i] for i in range(1, k + 1)) for n in range(1, max_n + 1)]
        inverses.append(_series_inverse(b, max_n))
    return [[_exact(inverses[k - 1][n] - inverses[k][n]) for k in range(1, n + 1)] for n in range(1, max_n + 1)]


def _central_factorial_t(t, max_n):
    """Rows n >= 0, k = 0..n, of F(t, n, k) = (1/(2k)!) Sum_{j=0..2k} (-1)^j binomial(2k, j) (t+k-j)^(2n)."""
    return [[_exact(Fraction(sum((-1) ** j * comb(2 * k, j) * (t + k - j) ** (2 * n) for j in range(2 * k + 1)),
                             factorial(2 * k))) for k in range(n + 1)] for n in range(max_n + 1)]


def A394692(max_n):
    """Generalized central factorial numbers F(1, n, k); rows n >= 0, k = 0..n.

    Uses the name: T(n, k) = (1/(2k)!) Sum_{j=0..2k} (-1)^j binomial(2k, j) (1+k-j)^(2n).
    """
    return _central_factorial_t(1, max_n)


def A375252(max_n):
    """Numerators of the first Sylvester wave W1([n], x); rows n >= 1, k = 0..n-1.

    Uses the entry's formula T(n, k) = [x^k] p(n), p(n) = W(n) denominator(W(n)),
    W(n) = [t^(-1)] exp(t x)/Prod_{k=1..n} (1 - exp(-t k)); the denominator of a polynomial with
    rational coefficients is the lcm of the denominators of its coefficients (so the row is the
    primitive integer multiple of W(n) with positive leading coefficient).  Writing
    1 - exp(-u) = u g(u), W(n) = (1/n!) [t^(n-1)] exp(t x) H_n(t) with H_n(t) = Prod_{k=1..n} 1/g(k t),
    so [x^j] W(n) = [t^(n-1-j)] H_n(t) / (n! j!).
    """
    order = max_n
    g = [Fraction((-1) ** i, factorial(i + 1)) for i in range(order + 1)]
    g_inv = _series_inverse(g, order)
    h = [Fraction(1)] + [Fraction(0)] * order
    rows = []
    for n in range(1, max_n + 1):
        scaled = [c * n ** i for i, c in enumerate(g_inv)]
        h = [sum(h[j] * scaled[i - j] for j in range(i + 1)) for i in range(order + 1)]
        w = [h[n - 1 - j] / (factorial(n) * factorial(j)) for j in range(n)]
        denominator = lcm(*[c.denominator for c in w])
        rows.append([_exact(c * denominator) for c in w])
    return rows


def A126182(max_n):
    """Pascal times Narayana matrix product; rows n >= 0, k = 0..n.

    Uses the name: T = P N with P(n, j) = binomial(n, j) (A007318) and the Narayana triangle
    N(j, k) = binomial(j, k) binomial(j+1, k)/(k+1) (A001263 with offset 0, as in the entry's
    PARI program), so T(n, k) = Sum_{j=k..n} binomial(n, j) N(j, k).
    """
    def narayana(j, k):
        return _exact(Fraction(comb(j, k) * comb(j + 1, k), k + 1))
    return [[sum(comb(n, j) * narayana(j, k) for j in range(k, n + 1)) for k in range(n + 1)]
            for n in range(max_n + 1)]


def A108267(max_n):
    """Rows n >= 0, k = 0..n.

    Uses the name: T(n, k) = [x^k] (1-x)^(n+1) Sum_{j=0..n} binomial(n + n j + j, n j + j) x^j.
    """
    rows = []
    for n in range(max_n + 1):
        series = [comb(n + n * j + j, n * j + j) for j in range(n + 1)]
        one_minus_x = [comb(n + 1, i) * (-1) ** i for i in range(n + 2)]
        rows.append(_poly_mul(one_minus_x, series)[:n + 1])
    return rows


def A395457(max_n):
    """Generalized central factorial numbers F(3, n, k); rows n >= 0, k = 0..n.

    Uses the name: T(n, k) = (1/(2k)!) Sum_{j=0..2k} (-1)^j binomial(2k, j) (3+k-j)^(2n).
    """
    return _central_factorial_t(3, max_n)


def A395456(max_n):
    """Generalized central factorial numbers F(2, n, k); rows n >= 0, k = 0..n.

    Uses the name: T(n, k) = (1/(2k)!) Sum_{j=0..2k} (-1)^j binomial(2k, j) (2+k-j)^(2n).
    """
    return _central_factorial_t(2, max_n)


def _partial_bell_rows(x, max_n):
    """Rows n >= 0, k = 0..n, of the partial Bell polynomials B(n, k)(x[1], x[2], ...).

    Recurrence B(0, 0) = 1, B(n, 0) = 0 (n > 0), B(n, k) = Sum_{i=1..n-k+1} binomial(n-1, i-1) x[i] B(n-i, k-1).
    """
    b = [[0] * (max_n + 1) for _ in range(max_n + 1)]
    b[0][0] = 1
    for n in range(1, max_n + 1):
        for k in range(1, n + 1):
            b[n][k] = sum(comb(n - 1, i - 1) * x[i] * b[n - i][k - 1] for i in range(1, n - k + 2))
    return [b[n][:n + 1] for n in range(max_n + 1)]


def A394436(max_n):
    """Bell transform of the number of endofunctions n^n; rows n >= 0, k = 0..n.

    Uses the name (as in the entry's Maple program BellMatrix(n -> (n+1)^(n+1))): T(n, k) is the
    partial Bell polynomial B(n, k)(x_1, x_2, ...) with x_j = j^j, computed by the recurrence
    B(n, k) = Sum_{i=1..n-k+1} binomial(n-1, i-1) x_i B(n-i, k-1), B(0, 0) = 1.
    """
    return _partial_bell_rows([None] + [j ** j for j in range(1, max_n + 1)], max_n)


def A303675(max_n):
    """Faulhaber coefficients for sums of odd powers; rows n >= 1, k = 1..n.

    Uses the entry's formula T(n, k) = (1/m) Sum_{j=0..m} (-1)^j binomial(2m, j) (m-j)^(2n), m = n-k+1.
    """
    rows = []
    for n in range(1, max_n + 1):
        row = []
        for k in range(1, n + 1):
            m = n - k + 1
            row.append(_exact(Fraction(sum((-1) ** j * comb(2 * m, j) * (m - j) ** (2 * n) for j in range(m + 1)), m)))
        rows.append(row)
    return rows


def A297178(max_n):
    """Partitions of genus 2 of [n] with k parts; rows n >= 6, k = 2..n-4.

    Uses the entry's closed formula (R. Coquereaux, Mar 05 2024)
    T(n, k) = (-6(n-2)(n-1) - k^2 (5n-13) + k (5n^2-9n-8)) (n-4)! n! / (1440 (k-2)! k! (n-4-k)! (n-k)!).
    """
    rows = []
    for n in range(6, max_n + 1):
        row = []
        for k in range(2, n - 3):
            num = (-6 * (n - 2) * (n - 1) - k * k * (5 * n - 13) + k * (5 * n * n - 9 * n - 8))
            num *= factorial(n - 4) * factorial(n)
            den = 1440 * factorial(k - 2) * factorial(k) * factorial(n - 4 - k) * factorial(n - k)
            row.append(_exact(Fraction(num, den)))
        rows.append(row)
    return rows


def A248727(max_n):
    """Face numbers of the stellahedra, A046802(x, y) -> A046802(x, y+1); rows n >= 0, k = 0..n.

    Uses the name: the row polynomial is h_n(y+1), where h_n(y) = Sum_k A046802(n, k) y^k and A046802
    is computed from its definition A046802(n, k) = Sum_{j=k..n} binomial(n, j) E1(j, j-k), with E1
    the Eulerian numbers A173018 (E1(0, 0) = 1; permutations of [j] with i ascents), so
    T(n, j) = Sum_{k=j..n} binomial(k, j) A046802(n, k).
    """
    e = [[1]]
    for j in range(1, max_n + 1):
        prev = e[-1] + [0]
        e.append([(i + 1) * prev[i] + ((j - i) * prev[i - 1] if i else 0) for i in range(j)] + [0])
    rows = []
    for n in range(max_n + 1):
        h = [sum(comb(n, j) * (e[j][j - k] if j - k < len(e[j]) else 0) for j in range(k, n + 1))
             for k in range(n + 1)]
        rows.append([sum(comb(k, j) * h[k] for k in range(j, n + 1)) for j in range(n + 1)])
    return rows


def A181613(max_n):
    """Coefficients of nc(x, y) = 1/cn(x, y); rows n >= 1, m = 0..n-1.

    Uses the name: nc(x, y) = Sum_{n>0} Sum_{m=0..n-1} (-1)^m T(n, m) x^(2n) y^(2m)/(2n)! (plus the
    constant term 1), i.e. T(n, m) = (-1)^m [y^(2m)] (2n)! [x^(2n)] 1/cn(x, y).  The Taylor
    coefficients of cn come from the system sn' = cn dn, cn' = -sn dn, dn' = -m sn cn (m = y^2),
    and those of 1/cn from Sum_j binomial(n, j) C_j N_(n-j) = [n = 0].
    """
    _, c, _ = _jacobi_egf(2 * max_n)
    nc = [[1]]
    for n in range(1, 2 * max_n + 1):
        acc = [0]
        for j in range(1, n + 1):
            acc = _poly_add(acc, _poly_scale(_poly_mul(c[j], nc[n - j]), -comb(n, j)))
        nc.append(acc)
    return [[(-1) ** m * x for m, x in enumerate(_pad(nc[2 * n], n))] for n in range(1, max_n + 1)]


def A154537(max_n):
    """T(n, m) = [x^m] exp(-x) Sum_{j>=0} (2j+1)^n x^j/j!; rows n >= 0, m = 0..n.

    Uses the definition, multiplied out: T(n, m) = Sum_{j=0..m} (2j+1)^n (-1)^(m-j)/(j! (m-j)!),
    which is the entry's formula T(n, m) = (1/m!) Sum_{j=0..m} (-1)^(m-j) binomial(m, j) (2j+1)^n.
    """
    return [[_exact(Fraction(sum((-1) ** (m - j) * comb(m, j) * (2 * j + 1) ** n for j in range(m + 1)),
                             factorial(m))) for m in range(n + 1)] for n in range(max_n + 1)]


def _bell_transform_rows(step, max_n):
    """Rows n >= 1, m = 1..n, of a(n+1,m) = (step*n + m) a(n,m) + a(n,m-1), a(1,1) = 1."""
    rows = [[1]]
    for n in range(1, max_n):
        prev = rows[-1]
        row = []
        for m in range(1, n + 2):
            up = prev[m - 1] if m <= n else 0
            left = prev[m - 2] if m >= 2 else 0
            row.append((step * n + m) * up + left)
        rows.append(row)
    return rows


def A132056(max_n):
    """Bell transform of Product_{k=0..n} (7k+1) without column 0; rows n >= 1, m = 1..n.

    Uses the stated recurrence a(n+1,m) = (7n+m) a(n,m) + a(n,m-1), a(1,1) = 1, a(n,m) = 0 for n < m.
    """
    return _bell_transform_rows(7, max_n)


def A092082(max_n):
    """Generalized Stirling numbers S2(7; n, m); rows n >= 1, m = 1..n.

    Uses the stated recurrence a(n+1,m) = (6n+m) a(n,m) + a(n,m-1), a(1,1) = 1, a(n,m) = 0 for n < m.
    """
    return _bell_transform_rows(6, max_n)


def A060627(max_n):
    """Coefficients of cn(x, y); rows n >= 1, k = 0..n-1.

    Uses the name: 1 + Sum_{n>=1} Sum_{k=0..n-1} (-1)^n T(n, k) y^(2k) x^(2n)/(2n)! = cn(x, y), i.e.
    row n is (-1)^n (2n)! [x^(2n)] cn(x, y) as a polynomial in m = y^2, with the Taylor coefficients
    of cn computed from the system sn' = cn dn, cn' = -sn dn, dn' = -m sn cn, sn(0) = 0,
    cn(0) = dn(0) = 1.
    """
    _, c, _ = _jacobi_egf(2 * max_n)
    return [[(-1) ** n * x for x in _pad(c[2 * n], n)] for n in range(1, max_n + 1)]


def A049385(max_n):
    """Generalized Stirling numbers S2(6; n, m); rows n >= 1, m = 1..n.

    Uses the stated recurrence a(n+1,m) = (5n+m) a(n,m) + a(n,m-1), a(1,1) = 1, a(n,m) = 0 for n < m.
    """
    return _bell_transform_rows(5, max_n)


ENTRIES = {
    "A163940": (A163940, 0), "A060628": (A060628, 0), "A144089": (A144089, 0),
    "A055105": (A055105, 1), "A394692": (A394692, 0), "A375252": (A375252, 1),
    "A126182": (A126182, 0), "A108267": (A108267, 0), "A395457": (A395457, 0),
    "A395456": (A395456, 0), "A394436": (A394436, 0), "A303675": (A303675, 1),
    "A297178": (A297178, 6), "A248727": (A248727, 0), "A181613": (A181613, 1),
    "A154537": (A154537, 0), "A132056": (A132056, 1), "A092082": (A092082, 1),
    "A060627": (A060627, 1), "A049385": (A049385, 1),
}


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--entry", choices=sorted(ENTRIES), required=True)
    parser.add_argument("--max-n", type=int, default=8, help="index of the last row")
    args = parser.parse_args()
    function = ENTRIES[args.entry][0]
    rows = function(args.max_n)
    print(", ".join(str(x) for row in rows for x in row))


if __name__ == "__main__":
    main()
