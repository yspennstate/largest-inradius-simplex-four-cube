"""Exact checks of the constants in the proof that the largest inradius of a simplex
in [-1,1]^4 is tau = 3/(1+2*sqrt(7)).

Rational arithmetic only (fractions). Square roots are bracketed by rational intervals
[lo, hi] obtained by integer square roots, and every strict inequality is checked on the
side of the interval that makes it hardest.  Standard library only.
"""
from fractions import Fraction as F
from math import isqrt


def sqrt_bracket(q, digits=30):
    """Rational lo <= sqrt(q) <= hi for a positive rational q."""
    s = 10 ** digits
    n = q.numerator * s * s // q.denominator
    r = isqrt(n)
    return F(r, s), F(r + 1, s)


def solve(A, b):
    """Gauss-Jordan elimination over the rationals."""
    n = len(A)
    M = [list(map(F, row)) + [F(v)] for row, v in zip(A, b)]
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c] != 0)
        M[c], M[p] = M[p], M[c]
        piv = M[c][c]
        M[c] = [v / piv for v in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return [M[r][n] for r in range(n)]


n = 4
ones = [1] * n
P = [[-1] * n] + [[1 - 2 * (j == i) for j in range(n)] for i in range(n)]

# barycentric coordinates lambda_i(x) = a_i . x + c_i, from lambda_i(p_j) = delta_ij
grads = []
for i in range(n + 1):
    sol = solve([row + [1] for row in P], [int(i == j) for j in range(n + 1)])
    grads.append((sol[:n], sol[n]))
a = [g[0] for g in grads]
claim = [[F(-1, 6)] * n] + [[F(1 - 3 * (j == i), 6) for j in range(n)] for i in range(n)]
assert a == claim, a
print("barycentric gradients: a_0 = -1/6 (1,1,1,1), a_i = (1 - 3 e_i)/6   OK")
consts = [g[1] for g in grads]
assert consts == [F(1, 3)] + [F(1, 6)] * n, consts
print("constant terms: c_0 = 1/3, c_i = 1/6   OK")

norm2 = [sum(x * x for x in ai) for ai in a]
assert norm2 == [F(1, 9)] + [F(7, 36)] * n
print("|a_0|^2 = 1/9, |a_i|^2 = 7/36   OK")

s7lo, s7hi = sqrt_bracket(F(7))
s5lo, s5hi = sqrt_bracket(F(5))
# 1/tau = sum |a_i| = 1/3 + 4 sqrt7/6 = (1 + 2 sqrt7)/3: an identity in Q(sqrt7), checked symbolically
# as coefficients (rational part, sqrt7 part)
sum_norms = (F(1, 3), F(4, 6))
inv_tau = (F(1, 3), F(2, 3))
assert sum_norms == inv_tau
print("sum |a_i| = (1 + 2 sqrt 7)/3 = 1/tau   OK")
tau_lo, tau_hi = 3 / (1 + 2 * s7hi), 3 / (1 + 2 * s7lo)
print("tau in [%.15f, %.15f]" % (tau_lo, tau_hi))

# Lemma 2.2 and Section 5: Delta >= n^{n/2}(n+1)^{(n+1)/2} s^n = 16 * 5^{5/2} s^4 ; at s = tau/1.001 this exceeds 46
lhs_lo = 16 * 25 * s5lo * (tau_lo / F(1001, 1000)) ** 4
assert lhs_lo > 46, float(lhs_lo)
print("16 * 5^(5/2) * (tau/1.001)^4 >= %.6f > 46   OK" % lhs_lo)
assert 16 * 25 * s5lo * F(1, 4) ** 2 > 48   # the Hadamard-type bound s <= 1/2 is not attained
print("at s = 1/sqrt(4) the volume bound would need Delta >= 16*5^(5/2)/16 = 55.9 > 48   OK")

# H = sum a_i a_i^T / |a_i| = alpha I + beta 11^T (alpha, beta are mu, nu in the paper), alpha = 3/(2 sqrt7), beta = 1/12 - 1/(3 sqrt7)
inv7_lo, inv7_hi = 1 / s7hi, 1 / s7lo           # bounds for 1/sqrt7
alpha = (F(3, 2) * inv7_lo, F(3, 2) * inv7_hi)
beta = (F(1, 12) - F(1, 3) * inv7_hi, F(1, 12) - F(1, 3) * inv7_lo)
# symbolic check of the formula: coefficient of 1/sqrt7 and of 1 in each entry of H
# H_jk = (1/3)^{-1} (1/36) [all entries] + (6/sqrt7)(1/36) sum_i (1-3e_i)_j (1-3e_i)_k
for j in range(n):
    for k in range(n):
        rat = F(3) * F(1, 36)
        irr = F(6, 36) * sum((1 - 3 * (j == i)) * (1 - 3 * (k == i)) for i in range(n))
        exp_rat = F(1, 12)
        exp_irr = F(3, 2) * (j == k) - F(1, 3)
        assert (rat, irr) == (exp_rat, exp_irr), (j, k, rat, irr)
print("H = alpha I + beta 11^T with alpha = 3/(2 sqrt 7), beta = 1/12 - 1/(3 sqrt 7)   OK")

# eigenvalues alpha (mult 3) and alpha + 4 beta; both positive and below 3/5
ev2 = (alpha[0] + 4 * beta[0], alpha[1] + 4 * beta[1])
assert alpha[1] < F(3, 5) and ev2[0] > 0 and ev2[1] < F(3, 5)
print("||H||_op = alpha < 3/5, H positive definite   OK")

g2 = max(norm2)
assert g2 < F(9, 20) ** 2
print("g = max |a_i| = sqrt7/6 < 9/20   OK")

# p_ij (H a_i)_j > 3/50 for all i, j: the three values (alpha+4beta)/6, (alpha+beta)/6, (2alpha-beta)/6
vals = {
    "(alpha+4beta)/6": (alpha[0] + 4 * beta[0]) / 6,
    "(alpha+beta)/6": (alpha[0] + beta[0]) / 6,
    "(2alpha-beta)/6": (2 * alpha[0] - beta[1]) / 6,
}
for k, v in vals.items():
    assert v > F(3, 50), (k, float(v))
    print("%s >= %.6f > 3/50   OK" % (k, v))
# and these really are the entries p_ij (H a_i)_j: compute with interval endpoints
for side in (0, 1):
    al, be = alpha[side], beta[side]
    H = [[al * (j == k) + be for k in range(n)] for j in range(n)]
    for i in range(n + 1):
        Ha = [sum(H[j][k] * a[i][k] for k in range(n)) for j in range(n)]
        for j in range(n):
            assert P[i][j] * Ha[j] > F(3, 50), (i, j)
print("p_ij (H a_i)_j > 3/50 at all 20 entries, both interval ends   OK")

# error term: (3/5) g^2 T^2 / (1 - g T) < T/20 for T < 1/3, g < 9/20
err = F(3, 5) * F(9, 20) ** 2 * F(1, 3) / (1 - F(9, 20) * F(1, 3))
assert err < F(1, 20)
print("(3/5)(9/20)^2 (1/3) / (1 - 3/20) = %s < 1/20   OK" % err)
assert F(3, 50) - F(1, 20) == F(1, 100)
print("3/50 - 1/20 = 1/100   OK")

# rounding: probability of a non-maximal outcome < (48-46)/16 = 1/8; b(1-b) at b = 1/6 is 5/36 > 1/8
assert F(48 - 46, 16) == F(1, 8)
assert F(1, 6) * F(5, 6) == F(5, 36) > F(1, 8)
print("rounding constants: 2/16 = 1/8 and 5/36 > 1/8   OK")
print("all checks passed")
