"""Independent multistart check: largest inradius of an n-simplex with vertices in [-1,1]^n.

Claim checked: for n = 4 the maximum is 3/(1+2 sqrt 7) = 0.4768336...,
attained only by the 16 sign changes of conv{-1, 1-2e_1, ..., 1-2e_4}.
Inradius of a simplex = 1 / sum_i |a_i|, a_i the gradients of the barycentric coordinates.
Method: projected gradient ascent on the box (central-difference gradient, backtracking line search), numpy only.
Usage: python3 check_cube_inradius_multistart.py N STARTS SEED [MAXSTEP]
"""
import sys, math
import numpy as np
CAP = float(sys.argv[4]) if len(sys.argv) > 4 else 0.5
ITERS = int(sys.argv[5]) if len(sys.argv) > 5 else 3000
HIT_LIMIT = 0   # starts that used every iteration (may be unconverged)


def inradius(flat, n):
    X = flat.reshape(n + 1, n)
    A = np.hstack([X, np.ones((n + 1, 1))])
    if abs(np.linalg.det(A)) < 1e-12:
        return 0.0
    G = np.linalg.inv(A)[:n, :]          # column i = gradient a_i of barycentric coordinate i
    return 1.0 / np.linalg.norm(G, axis=0).sum()


def grad(f, x, h=1e-7):
    g = np.empty_like(x)
    for j in range(x.size):
        e = np.zeros_like(x); e[j] = h
        g[j] = (f(np.clip(x + e, -1, 1)) - f(np.clip(x - e, -1, 1))) / (np.clip(x[j] + h, -1, 1) - np.clip(x[j] - h, -1, 1))
    return g


def ascend(x, n, iters=3000):
    f = lambda y: inradius(y, n)
    global HIT_LIMIT
    fx = f(x); step = CAP
    for it in range(iters):
        if it == iters - 1:
            HIT_LIMIT += 1
        g = grad(f, x)
        improved = False
        while step > 1e-14:
            y = np.clip(x + step * g, -1, 1)
            fy = f(y)
            if fy > fx + 1e-16:
                x, fx = y, fy; improved = True; step = min(step * 2, CAP); break
            step /= 2
        if not improved:
            break
    return fx, x


def main():
    n = int(sys.argv[1]); starts = int(sys.argv[2]); seed = int(sys.argv[3])
    rng = np.random.default_rng(seed)
    best = []
    for _ in range(starts):
        best.append(ascend(rng.uniform(-1, 1, (n + 1) * n), n, ITERS))
    best.sort(key=lambda p: -p[0])
    vals = np.array([b[0] for b in best])
    print("n", n, "starts", starts, "seed", seed, "maxstep", CAP)
    print("best", repr(vals[0]))
    if n == 4:
        tau = 3 / (1 + 2 * math.sqrt(7))
        print("tau", repr(tau), "best - tau", vals[0] - tau)
        print("starts within 1e-6 of tau", int((np.abs(vals - tau) < 1e-6).sum()),
              "above tau + 1e-9", int((vals > tau + 1e-9).sum()))
    if n == 3:
        ref = 1 / math.sqrt(3)
        print("1/sqrt3", repr(ref), "best - ref", vals[0] - ref,
              "starts within 1e-6", int((np.abs(vals - ref) < 1e-6).sum()))
    print("starts that hit the iteration limit", HIT_LIMIT, "of", starts, "(iters", ITERS, ")")
    print("top 8 values", [round(float(v), 9) for v in vals[:8]])
    print("best vertices (rounded 6)")
    print(np.round(best[0][1].reshape(n + 1, n), 6))


if __name__ == "__main__":
    main()
