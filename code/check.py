from fractions import Fraction
from itertools import product

def determinant(matrix):
    a = [row[:] for row in matrix]
    n = len(a)
    if n == 0:
        return 1
    sign = 1
    previous = 1
    for j in range(n - 1):
        pivot_row = next((i for i in range(j, n)
                          if a[i][j] != 0), None)
        if pivot_row is None:
            return 0
        if pivot_row != j:
            a[j], a[pivot_row] = a[pivot_row], a[j]
            sign = -sign
        pivot = a[j][j]
        for i in range(j + 1, n):
            for k in range(j + 1, n):
                value = pivot * a[i][k] - a[i][j] * a[j][k]
                assert value % previous == 0
                a[i][k] = value // previous
            a[i][j] = 0
        previous = pivot
    return sign * a[-1][-1]

def negative_generator(rates, phase):
    p = len(rates)
    a = [[0] * (2 * p) for _ in range(2 * p)]
    for i, r in enumerate(rates):
        prev = (i - 1) % p
        nxt = (i + 1) % p
        a[i][p + i] -= 1
        a[i][p + prev] += phase if i == 0 else 1
        a[p + i][i] += 2
        a[p + i][nxt] -= 2 * (phase if i == p - 1 else 1)
        a[p + i][p + i] += r // 2
    return a

def linear_coefficient(a):
    total = 0
    for j in range(len(a)):
        minor = [row[:j] + row[j + 1:]
                 for i, row in enumerate(a) if i != j]
        total += determinant(minor)
    return total

def coefficients(rates):
    periodic = negative_generator(rates, 1)
    antiperiodic = negative_generator(rates, -1)
    return (determinant(periodic),
            determinant(antiperiodic),
            linear_coefficient(periodic))

counts = []
total = 0
nonuniform = 0
for p in range(1, 9):
    count = 0
    for rates in product((0, 2), repeat=p):
        if any(rates[i - 1] + rates[i] == 0 for i in range(p)):
            continue
        h = sum(rates) // 2
        constant, twisted, slope = coefficients(rates)
        assert constant == 0
        assert twisted == 4 * 2 ** p
        assert slope == p * h * 2 ** (p - 1)
        effective = Fraction(p * p * twisted, 8 * slope)
        assert effective == Fraction(p, h)
        assert effective == Fraction(2 * p, sum(rates))
        count += 1
        nonuniform += int(h < p)
    counts.append(count)
    total += count

assert counts == [1, 3, 4, 7, 11, 18, 29, 47]
assert total == 120
assert nonuniform == 112
assert coefficients((0, 2, 2)) == (0, 32, 24)
assert coefficients((0, 2, 0, 2)) == (0, 64, 64)
assert coefficients((0, 0, 0)) == (0, 32, 0)

print("admissible periods", counts)
print("total", total, "nonuniform", nonuniform)
print("period three", coefficients((0, 2, 2)))
print("period four", coefficients((0, 2, 0, 2)))
print("zero damping control", coefficients((0, 0, 0)))
print("all exact harmonic dispersion checks passed")
