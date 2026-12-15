#!/usr/bin/env python3
"""Exact rows of 20 OEIS triangles, for b-file proposals.

Usage: triangle_rows.py --entry A143492 --max-n 8

Prints the flattened rows, from the first row of the entry up to the row with index
--max-n (the row index n of the entry itself), as one comma-separated line.  Each
function below is named after its A-number, returns a list of rows (lists of Python
integers), and states in its docstring the formula of the entry that it implements.
Standard library only; all arithmetic is exact.
"""
import argparse
from fractions import Fraction
from math import comb, factorial, perm


def _exact_div(a, b):
    q, r = divmod(a, b)
    assert r == 0, "division not exact"
    return q


def _unsigned_stirling1(size):
    """Table c[n][k] of unsigned Stirling numbers of the first kind, n, k <= size."""
    c = [[0] * (size + 1) for _ in range(size + 1)]
    c[0][0] = 1
    for n in range(1, size + 1):
        for k in range(1, n + 1):
            c[n][k] = c[n - 1][k - 1] + (n - 1) * c[n - 1][k]
    return c


def _stirling2(size):
    """Table s[n][k] of Stirling numbers of the second kind, n, k <= size."""
    s = [[0] * (size + 1) for _ in range(size + 1)]
    s[0][0] = 1
    for n in range(1, size + 1):
        for k in range(1, n + 1):
            s[n][k] = s[n - 1][k - 1] + k * s[n - 1][k]
    return s


def _r_stirling1_rows(r, max_n):
    """Rows n = r..max_n, entries k = r..n, of x^r (x+r)(x+r+1)...(x+n-1)."""
    rows = []
    poly = [1]
    for n in range(r, max_n + 1):
        if n > r:
            i = n - 1
            new = [0] * (len(poly) + 1)
            for k, c in enumerate(poly):
                new[k + 1] += c
                new[k] += i * c
            poly = new
        rows.append(list(poly))
    return rows


def A143492(max_n):
    """Unsigned 3-Stirling numbers of the first kind, rows n >= 3, k = 3..n.

    Uses the stated row g.f. Sum_{k=3..n} T(n,k) x^k = x^3 (x+3)(x+4)...(x+n-1).
    """
    return _r_stirling1_rows(3, max_n)


def A143493(max_n):
    """Unsigned 4-Stirling numbers of the first kind, rows n >= 4, k = 4..n.

    Uses the stated row g.f. Sum_{k=4..n} T(n,k) x^k = x^4 (x+4)(x+5)...(x+n-1).
    """
    return _r_stirling1_rows(4, max_n)


def _r_stirling2_rows(r, max_n):
    """Rows n = r..max_n, k = r..n, with T(n+r,k+r) = (1/k!) Sum_i (-1)^(k-i) C(k,i) (i+r)^n."""
    rows = []
    for n in range(r, max_n + 1):
        m = n - r
        row = []
        for k in range(m + 1):
            total = sum((-1) ** (k - i) * comb(k, i) * (i + r) ** m for i in range(k + 1))
            row.append(_exact_div(total, factorial(k)))
        rows.append(row)
    return rows


def A143494(max_n):
    """2-Stirling numbers of the second kind, rows n >= 2, k = 2..n.

    Uses the stated T(n+2,k+2) = (1/k!) Sum_{i=0..k} (-1)^(k-i) C(k,i) (i+2)^n.
    """
    return _r_stirling2_rows(2, max_n)


def A143495(max_n):
    """3-Stirling numbers of the second kind, rows n >= 3, k = 3..n.

    Uses the stated T(n+3,k+3) = (1/k!) Sum_{i=0..k} (-1)^(k-i) C(k,i) (i+3)^n.
    """
    return _r_stirling2_rows(3, max_n)


def A143496(max_n):
    """4-Stirling numbers of the second kind, rows n >= 4, k = 4..n.

    Uses the stated T(n+4,k+4) = (1/k!) Sum_{i=0..k} (-1)^(k-i) C(k,i) (i+4)^n.
    """
    return _r_stirling2_rows(4, max_n)


def _lah_rows(r, max_n):
    """Rows n = r..max_n, k = r..n, of T(n,k) = (n-r)!/(k-r)! * binomial(n+r-1, k+r-1)."""
    return [
        [_exact_div(factorial(n - r), factorial(k - r)) * comb(n + r - 1, k + r - 1)
         for k in range(r, n + 1)]
        for n in range(r, max_n + 1)
    ]


def A143498(max_n):
    """Unsigned 3-Lah numbers, rows n >= 3, k = 3..n.

    Uses the stated T(n,k) = (n-3)!/(k-3)! * binomial(n+2,k+2).
    """
    return _lah_rows(3, max_n)


def A143499(max_n):
    """Unsigned 4-Lah numbers, rows n >= 4, k = 4..n.

    Uses the stated T(n,k) = (n-4)!/(k-4)! * binomial(n+3,k+3).
    """
    return _lah_rows(4, max_n)


def A145901(max_n):
    """Type B f-vectors, rows n >= 0, k = 0..n.

    Uses the stated T(n,k) = Sum_{i=0..k} (-1)^(k-i) C(k,i) (2i+1)^n.
    """
    return [
        [sum((-1) ** (k - i) * comb(k, i) * (2 * i + 1) ** n for i in range(k + 1))
         for k in range(n + 1)]
        for n in range(max_n + 1)
    ]


def A214406(max_n):
    """Second-order Eulerian numbers of type B, rows n >= 0, k = 0..n.

    Uses the stated recurrence T(n,k) = (4n-2k-1) T(n-1,k-1) + (2k+1) T(n-1,k) with T(0,0) = 1
    and T(n,k) = 0 outside 0 <= k <= n.
    """
    rows = [[1]]
    for n in range(1, max_n + 1):
        prev = rows[-1]
        row = []
        for k in range(n + 1):
            left = prev[k - 1] if k >= 1 else 0
            up = prev[k] if k < n else 0
            row.append((4 * n - 2 * k - 1) * left + (2 * k + 1) * up)
        rows.append(row)
    return rows


def A269940(max_n):
    """Rows n >= 0, k = 0..n.

    Uses the name: T(n,k) = Sum_{m=0..k} (-1)^(m+k) binomial(n+k,n+m) |Stirling1(n+m,m)|.
    """
    c = _unsigned_stirling1(2 * max_n + 1)
    return [
        [sum((-1) ** (m + k) * comb(n + k, n + m) * c[n + m][m] for m in range(k + 1))
         for k in range(n + 1)]
        for n in range(max_n + 1)
    ]


def A259456(max_n):
    """Coefficients of |Stirling1(n, n-j)| in binomial coefficients, rows 0.. (row = j - 1).

    Uses the entry's definition (Knuth's expansion, see its example):
    |S1(n, n-j)| = Sum_{k=1..j} p(j,k) binomial(n, j+k).  Since |S1(n, n-j)| vanishes for
    n <= j, p(j,k) is the (j+k)-th forward difference at 0, Sum_i (-1)^(j+k-i) C(j+k,i) |S1(i,i-j)|.
    Row r of the triangle is (p(r+1,1), ..., p(r+1,r+1)).
    """
    size = 2 * (max_n + 1)
    c = _unsigned_stirling1(size)
    rows = []
    for r in range(max_n + 1):
        j = r + 1
        f = [c[i][i - j] if i >= j else 0 for i in range(2 * j + 1)]
        rows.append([
            sum((-1) ** (j + k - i) * comb(j + k, i) * f[i] for i in range(j + k + 1))
            for k in range(1, j + 1)
        ])
    return rows


def _second_order_eulerian(n_max):
    """Rows E2(n, j), j = 0..n, of A201637 (A008517 shifted): E2(n,n) = 0."""
    rows = [[1]]
    for n in range(1, n_max + 1):
        # A008517: T(n,k) = k*T(n-1,k) + (2n-k)*T(n-1,k-1), 1 <= k <= n; E2(n,j) = T(n,j+1).
        prev = {k + 1: v for k, v in enumerate(rows[-1])}
        row = [k * prev.get(k, 0) + (2 * n - k) * prev.get(k - 1, 0) for k in range(1, n + 1)]
        rows.append(row + [0])  # entries j = k - 1 = 0..n-1, then E2(n,n) = 0
    return rows


def A112493(max_n):
    """Rows n >= 0, k = 0..n, of T(n,k) = Sum_{j=0..n} binomial(n-j, n-k) E2(n,j).

    Uses the name; E2 are the second-order Eulerian numbers A201637, computed here from the
    recurrence of A008517, T(n,k) = k T(n-1,k) + (2n-k) T(n-1,k-1), T(1,1) = 1.
    """
    e2 = _second_order_eulerian(max_n)
    return [
        [sum(comb(n - j, n - k) * e2[n][j] for j in range(n + 1)) for k in range(n + 1)]
        for n in range(max_n + 1)
    ]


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


def A035469(max_n):
    """Rows n >= 1, m = 1..n; Bell transform of the triple factorials.

    Uses the stated recurrence a(n+1,m) = (3n+m) a(n,m) + a(n,m-1), a(1,1) = 1, a(n,m) = 0 for n < m.
    """
    return _bell_transform_rows(3, max_n)


def A049029(max_n):
    """Rows n >= 1, m = 1..n; Bell transform of the quartic factorials.

    Uses the stated recurrence a(n+1,m) = (4n+m) a(n,m) + a(n,m-1), a(1,1) = 1, a(n,m) = 0 for n < m.
    """
    return _bell_transform_rows(4, max_n)


def A111577(max_n):
    """Galton triangle, rows n >= 1, k = 1..n.

    Uses the name's recurrence T(n,k) = T(n-1,k-1) + (3k-2) T(n-1,k) with T(1,1) = 1.
    """
    rows = [[1]]
    for n in range(2, max_n + 1):
        prev = rows[-1]
        row = []
        for k in range(1, n + 1):
            left = prev[k - 2] if k >= 2 else 0
            up = prev[k - 1] if k <= n - 1 else 0
            row.append(left + (3 * k - 2) * up)
        rows.append(row)
    return rows


def A008958(max_n):
    """Central factorial numbers, rows n >= 0, k = 0..n.

    Uses the stated g.f. of the i-th right-hand column, x / Prod_{j=1..i+1} (1 - (2j-1)^2 x):
    T(n, n-i) is the coefficient of x^(n-i+1) in it.
    """
    size = max_n + 2
    columns = []
    series = [1] + [0] * (size)  # 1 / empty product
    for i in range(max_n + 1):
        a = (2 * i + 1) ** 2  # multiply by 1 / (1 - a x)
        new = [0] * (size + 1)
        run = 0
        for d in range(size + 1):
            run = series[d] + a * run
            new[d] = run
        series = new
        columns.append(series)  # coefficients of 1/Prod_{j=1..i+1}; x-shift handled below
    # column i has g.f. x * series_i(x); coefficient of x^(n-i+1) is series_i[n-i].
    return [[columns[n - k][k] for k in range(n + 1)] for n in range(max_n + 1)]


def A186695(max_n):
    """Type B analog of the ordered Bell numbers, rows n >= 1, k = 1..n.

    Uses the stated recurrence T(n,k) = (2k-1) (T(n-1,k) + T(n-1,k-1)) with T(n,1) = 1
    and T(1,k) = 0 for k >= 2.
    """
    rows = [[1]]
    for n in range(2, max_n + 1):
        prev = rows[-1]
        row = [1]
        for k in range(2, n + 1):
            up = prev[k - 1] if k <= n - 1 else 0
            row.append((2 * k - 1) * (up + prev[k - 2]))
        rows.append(row)
    return rows


def A156919(max_n):
    """Dirichlet eta polynomials, rows n >= 0, m = 0..n.

    Uses the stated T(n,m) = (2m+2) T(n-1,m) + (2n-2m+1) T(n-1,m-1) with T(n,0) = 2^n, T(n,n) = 1.
    """
    rows = [[1]]
    for n in range(1, max_n + 1):
        prev = rows[-1]
        row = [2 ** n]
        for m in range(1, n):
            row.append((2 * m + 2) * prev[m] + (2 * n - 2 * m + 1) * prev[m - 1])
        row.append(1)
        rows.append(row)
    return rows


def _a050446(n_max, m_max):
    """Array T(n,m) of A050446, 0 <= n <= n_max, 0 <= m <= m_max, from its stated recurrence.

    T(n,m) = T(n,m-1) + Sum_{k=0..(n-1)/2} T(2k,m-1) T(n-1-2k,m).  The entry's array has
    T(n,0) = 1 for every n (its first column), which supplies the starting values.
    """
    t = [[1] * (m_max + 1)] + [[1] + [0] * m_max for _ in range(n_max)]
    for m in range(1, m_max + 1):
        for n in range(1, n_max + 1):
            t[n][m] = t[n][m - 1] + sum(t[2 * k][m - 1] * t[n - 1 - 2 * k][m]
                                        for k in range((n - 1) // 2 + 1))
    return t


def A205497(max_n):
    """Zig-zag Eulerian triangle, rows n >= 0 (row n has max(1, n-1) entries).

    Uses the formula of Peter Luschny in the entry: for n < 2 the row is (1), otherwise
    T(n,k) = Sum_{j=0..k} (-1)^j binomial(n+1,j) A050446(n,k-j), k = 0..n-2, where A050446 is
    computed from its stated recurrence.
    """
    table = _a050446(max_n, max_n)
    rows = []
    for n in range(max_n + 1):
        if n < 2:
            rows.append([1])
        else:
            rows.append([sum((-1) ** j * comb(n + 1, j) * table[n][k - j] for j in range(k + 1))
                         for k in range(n - 1)])
    return rows


def _moduli_series_values(t, count):
    """Values at the integer t != 1 of (g D)^k x at x = 0 for k = 1..count, g = (1-t)/((1+x)^(t-1) - t).

    Power series in x with Fraction coefficients, truncated at order count + 1.
    """
    order = count + 1
    d = [Fraction(1)]
    for j in range(1, order + 1):
        d.append(d[-1] * (t - j) / j)  # coefficients of (1+x)^(t-1)
    d[0] -= t
    inverse = [Fraction(1) / d[0]]
    for n in range(1, order + 1):
        inverse.append(-sum(d[k] * inverse[n - k] for k in range(1, n + 1)) / d[0])
    g = [(1 - t) * c for c in inverse]
    f = [Fraction(0), Fraction(1)] + [Fraction(0)] * (order - 1)  # the series x
    values = []
    for _ in range(count):
        derivative = [(i + 1) * f[i + 1] for i in range(order)] + [Fraction(0)]
        f = [sum(g[i] * derivative[m - i] for i in range(m + 1)) for m in range(order + 1)]
        values.append(f[0])
    return values


def _newton_to_coefficients(nodes, values):
    """Integer coefficients (ascending) of the polynomial taking `values` at `nodes` (exact)."""
    divided = list(values)
    for level in range(1, len(nodes)):
        for i in range(len(nodes) - 1, level - 1, -1):
            divided[i] = (divided[i] - divided[i - 1]) / (nodes[i] - nodes[i - level])
    result = [Fraction(0)]
    basis = [Fraction(1)]
    for i, c in enumerate(divided):
        result += [Fraction(0)] * (len(basis) - len(result))
        for k, b in enumerate(basis):
            result[k] += c * b
        basis = [Fraction(0)] + basis  # multiply by (t - nodes[i])
        for k in range(len(basis) - 1):
            basis[k] -= nodes[i] * basis[k + 1]
    assert all(c.denominator == 1 for c in result), "non-integer coefficient"
    return [int(c) for c in result]


def A074060(max_n):
    """Poincare polynomials of the moduli spaces of stable genus 0 curves, rows n >= 3.

    Uses the operator formula of Tom Copeland in the entry: with g(x,t) = (1-t)/((1+x)^(t-1) - t),
    the row polynomial is [(g d/dx)^m x] at x = 0.  Read against the data, row n (n >= 3, the
    polynomial of degree n-3) is obtained with m = n-1; the entry's wording "offset 0, power n+1"
    is one step off.  All rows are evaluated exactly at the integer points t = 2, 3, ... and
    interpolated (Newton form, exact Fractions); the coefficients are checked to be integers.
    """
    top = max_n - 3  # degree of the last row
    nodes = list(range(2, top + 3))
    table = [_moduli_series_values(t, top + 2) for t in nodes]
    rows = []
    for degree in range(top + 1):
        # row of degree d is (g D)^(d+2) x, the entry number d+1 of each value list
        rows.append(_newton_to_coefficients(
            nodes[:degree + 1], [table[i][degree + 1] for i in range(degree + 1)]))
    return rows


ENTRIES = {
    "A143492": (A143492, 3), "A143493": (A143493, 4), "A143494": (A143494, 2),
    "A143495": (A143495, 3), "A143496": (A143496, 4), "A143498": (A143498, 3),
    "A143499": (A143499, 4), "A145901": (A145901, 0), "A214406": (A214406, 0),
    "A269940": (A269940, 0), "A112493": (A112493, 0), "A259456": (A259456, 0),
    "A035469": (A035469, 1), "A049029": (A049029, 1), "A111577": (A111577, 1),
    "A008958": (A008958, 0), "A186695": (A186695, 1), "A156919": (A156919, 0),
    "A205497": (A205497, 0), "A074060": (A074060, 3),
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
