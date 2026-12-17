"""Finite checks for A degree-nine counterexample. Run with Python 3.10+.

Standard library only. No numerical approximations or computer algebra package.
The arguments over number fields and for all shifts are given in the paper.
"""
from math import isqrt, prod

P = 199
A = 206
J = (0, 1, 4, 6, 13, 52)
T = (0, 1, 3) + tuple(4 + j for j in J)
U, V = (50, 156, 194), (1, 2, -3)
R = (128, 17, 54, 155, 75, 168, 194, 4, 1)
L = (188, 23, 41, 60, 18, 26, 184, 94, 1)


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def powers(rule):
    """Coefficient triples for successive powers of Z, using Z^3 = sum rule[i] Z^i."""
    rows = [(1, 0, 0)]
    for _ in range(max(T)):
        x, y, z = rows[-1]
        c, b, a = rule
        rows.append((z * c, x + z * b, y + z * a))
    return rows


def det(matrix):
    """Integer determinant by Laplace expansion with cached column subsets."""
    d = {0: 1}
    for row in matrix:
        new = {}
        for mask, val in d.items():
            for j, a in enumerate(row):
                if mask & (1 << j):
                    continue
                sign = (-1) ** ((mask >> (j + 1)).bit_count())
                key = mask | (1 << j)
                new[key] = new.get(key, 0) + sign * a * val
        d = new
    return d[(1 << len(matrix)) - 1]


def minor(matrix, i, j):
    return det([row[:j] + row[j + 1:] for k, row in enumerate(matrix) if k != i])


def modular_checks():
    check(all(P % d for d in range(2, isqrt(P) + 1)), "prime")
    check(all((u**3 - 2*u**2 + 4*u - 4) % P == 0 for u in U), "roots of f")
    check(all((v**3 - A*v + 6) % P == 0 for v in V), "roots of g")
    bases = tuple(u*v % P for u in U for v in V)
    check(len(set(bases)) == 9 and 0 not in bases, "distinct nonzero bases")
    M = [[pow(b, t, P) for b in bases] for t in T]
    check(det(M) % P == 0, "determinant mod 199")
    for rows, vec in ((M, R), (zip(*M), L)):
        check(all(vec) and vec[-1] == 1, "support and normalization")
        check(all(sum(a*b for a, b in zip(row, vec)) % P == 0 for row in rows),
              "kernel vector")
    # Reproduce the short pivot certificate in the text.
    B = [r[:8] for r in M[:8]]
    B[2], B[3] = B[3], B[2]
    pivots = []
    for k in range(8):
        pivots.append(B[k][k])
        for i in range(k + 1, 8):
            q = B[i][k] * pow(B[k][k], -1, P)
            B[i] = [(x - q*y) % P for x, y in zip(B[i], B[k])]
    check(pivots == [1, 50, 184, 143, 12, 42, 170, 173], "pivots")
    check(-prod(pivots) % P == 18, "leading minor")
    # Recompute every cofactor by a different algorithm, without elimination.
    for i in range(9):
        for j in range(9):
            c = (-1)**(i+j) * minor(M, i, j) % P
            check(c != 0 and c == 18 * L[i] * R[j] % P, f"cofactor {i+1},{j+1}")
    print("Mod 199    det = 0, leading 8 by 8 minor = 18, 81/81 nonzero cofactors")


def integer_checks():
    F = powers((4, -4, 2))
    G = powers((-6, A, 0))
    expected = [(1, 0), (0, 1), (8, -4), (-16, 16), (1024, -768),
                (-3539053051904, 2731599200256)]
    check([F[j] for j in J] == [(a, b, 0) for a, b in expected], "Berstel zeros")
    check(all(G[t][2] == 0 for t in (0, 1, 3)), "fixed zeros")
    # Verify P(XY) = 0 modulo f(X), g(Y) without taking a resultant.
    poly = (13824, -474624, 8147712, -139868480, 19776, 0, -24, 824, 0, 1)
    for i in range(3):
        for j in range(3):
            check(sum(c * F[t][i] * G[t][j] for t, c in enumerate(poly)) == 0,
                  "explicit polynomial")
    # Over Q at a = 206, n = 4. Evaluation of the nine coefficient
    # coordinates at all pairs of roots is an invertible change of columns.
    C = [[x*y for x in F[t] for y in G[t]] for t in T]
    check(det(C) == 0, "exact integer determinant")
    for i in range(9):
        check(any(minor(C, i, j) != 0 for j in range(9)), f"integer row deletion {i+1}")
    # Nonzero row-deletion minors of C imply rank 8 after each row
    # deletion in M. The full-support right kernel in the paper then
    # gives the column condition. Individual minors need not survive
    # arbitrary changes of the column basis.
    print("Integers   remainders and polynomial verified, det = 0, 9/9 row deletions have rank 8")


if __name__ == "__main__":
    modular_checks()
    integer_checks()
