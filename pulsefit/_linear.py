"""Small dense linear systems for the Newton and covariance calculations."""

from math import isfinite, sqrt
from operator import mul
from sys import float_info


def dot(a, b):
    """Inner product of equal-length real vectors."""
    return sum(map(mul, a, b))


def solve(matrix, rhs):
    """Scaled partial pivoting, including for indefinite timing blocks.

    Return None when the step cannot be determined reliably.
    """
    n = len(rhs)
    tolerance = 64 * float_info.epsilon * n
    a = []
    for row, target in zip(matrix, rhs):
        scale = max(map(abs, row))
        if not scale or not isfinite(scale):
            return None
        a.append([x / scale for x in row] + [target / scale])

    for k in range(n):
        pivot = max(range(k, n), key=lambda i: abs(a[i][k]))
        if not abs(a[pivot][k]) > tolerance:
            # Rows have unit maximum, but the columns can still differ by
            # orders of magnitude (e.g. template scale vs pedestal). Compare
            # a tiny pivot with its original row-scaled column before
            # declaring a rank loss. Near-dependent columns still fail.
            norm = max(abs(row[k]) / max(map(abs, row)) for row in matrix)
            if not abs(a[pivot][k]) > tolerance * norm:
                return None
        a[k], a[pivot] = a[pivot], a[k]
        for i in range(k + 1, n):
            factor = a[i][k] / a[k][k]
            for j in range(k + 1, n + 1):
                a[i][j] -= factor * a[k][j]

    answer = [0.0] * n
    for i in reversed(range(n)):
        value = a[i][n]
        for j in range(i + 1, n):
            value -= a[i][j] * answer[j]
        answer[i] = value / a[i][i]
    return answer if all(map(isfinite, answer)) else None


def inverse_positive_definite(h):
    """Factor the symmetric Hessian in place and invert via triangular solves.

    A stationary point with a zero or negative curvature is not a valid fit.
    Scale each pivot tolerance by its own diagonal to accommodate distinct
    units for times, scales and baseline.
    """
    n = len(h)
    tolerance = 64 * float_info.epsilon * n
    for i in range(n):
        if h[i][i] <= 0 or not all(map(isfinite, h[i])):
            return None
        for j in range(i + 1):
            pivot = h[i][j] - dot(h[i][:j], h[j][:j])
            if i == j:
                if not pivot > tolerance * h[i][i] or not isfinite(pivot):
                    return None
                h[i][i] = sqrt(pivot)
            else:
                h[i][j] = pivot / h[j][j]

    # Solve Lx = e_j. The inverse of H = LL^T is (L^-1)^T L^-1.
    columns = []
    for j in range(n):
        column = [0.0] * n
        for i in range(j, n):
            column[i] = (float(i == j) - dot(h[i][j:i], column[j:i])) / h[i][i]
        columns.append(column)
    inverse = tuple(tuple(dot(a, b) for b in columns) for a in columns)
    if not all(all(map(isfinite, row)) and row[i] > 0 for i, row in enumerate(inverse)):
        return None
    return inverse
