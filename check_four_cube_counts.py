"""Independent exact check of the corner-determinant facts used for the four-cube inradius.

For 5 distinct corners of [-1,1]^4, Delta = |det of rows (p_i, 1)|. Claims (Lemma 3.1 of the paper):
  counts by Delta: 0 -> 1360, 16 -> 2672, 32 -> 320, 48 -> 16;
  the 16 maximizers are the coordinate sign changes of P = {-1, 1-2e_1, ..., 1-2e_4};
  flipping any one of the 20 coordinates of a maximizer gives |det| <= 32.
Exact integer arithmetic (Fraction-free Bareiss), no numpy.
"""
from itertools import combinations, product
from collections import Counter


def det(m):
    m = [row[:] for row in m]
    n = len(m); sign = 1; prev = 1
    for k in range(n - 1):
        if m[k][k] == 0:
            for r in range(k + 1, n):
                if m[r][k] != 0:
                    m[k], m[r] = m[r], m[k]; sign = -sign; break
            else:
                return 0
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                m[i][j] = (m[i][j] * m[k][k] - m[i][k] * m[k][j]) // prev
        prev = m[k][k]
    return sign * m[n - 1][n - 1]


corners = [tuple(c) for c in product((-1, 1), repeat=4)]
cnt = Counter(); maxsets = []
for S in combinations(corners, 5):
    d = abs(det([list(p) + [1] for p in S]))
    cnt[d] += 1
    if d == 48:
        maxsets.append(frozenset(S))
print("counts", dict(sorted(cnt.items())))

P = [(-1, -1, -1, -1)] + [tuple(1 - 2 * (j == i) for j in range(4)) for i in range(4)]
orbit = {frozenset(tuple(s[j] * p[j] for j in range(4)) for p in P) for s in product((-1, 1), repeat=4)}
print("orbit size", len(orbit), "maximizers == orbit", set(maxsets) == orbit)

worst = 0
flips = Counter()
for S in maxsets:
    S = [list(p) for p in S]
    for i in range(5):
        for j in range(4):
            T = [r[:] for r in S]; T[i][j] = -T[i][j]
            d = abs(det([r + [1] for r in T]))
            flips[d] += 1
            worst = max(worst, d)
print("largest |det| after one flip", worst)
print("one-flip cases by |det|", dict(sorted(flips.items())), "total", sum(flips.values()))
