"""Exact rational check of one symmetric alias block, independent of LUTRA."""
from fractions import Fraction as Q

K = range(4)
# At even detector-frequency parity the Fourier sky is [1, 1, 1, 1].
# The opposite parity reverses both RHS signs and leaves the argument intact.
A = [[Q(int(i == j), 64) for j in K] for i in K]
B = [[Q(1, 256) for j in K] for i in K]
E = [[64 * (int(i == j) - Q(1, 8)) for j in K] for i in K]
a = [sum(row) for row in A]
b = [sum(row) for row in B]
assert a == b == [Q(1, 64)] * 4
assert all(sum((A[i][j] + B[i][j]) * E[j][k] for j in K) == int(i == k)
           for i in K for k in K)
stock = [sum((A[i][j] * b[i] - B[i][j] * a[i]) * E[i][j] for i in K) for j in K]
d1 = [sum((A[i][j] * b[k] - B[i][j] * a[k]) * E[j][k]
          for j in K for k in K) for i in K]
assert stock == [Q(3, 256)] * 4
assert d1 == [0] * 4
# At (4,4) the inverse-FFT phases undo the input signs in all 64 modes.
print("Stock raw peak", stock[0], "direct score", 64 * stock[0])
print("D1 raw peak", d1[0], "direct score", 64 * d1[0])
