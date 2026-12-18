"""Uncertified cross-checks; not part of any proof.

1. The certified enclosures of the one-dimensional Robin eigenvalues are
   compared with a finite-difference discretisation.
2. The two inequalities of verify_rectangles_neg.py are sampled at 20 000
   random points of their range.

Requires python-flint and NumPy.

Usage:  python sanity_check.py
"""
import math, random
import numpy as np
from robin_intervals import q_pos, rho_neg

def fd_eigs(beta, a=1.0, N=4000, k=7):
    # second-order finite differences with ghost-point Robin conditions
    h = a / N
    M = np.zeros((N + 1, N + 1))
    for i in range(N + 1):
        M[i, i] = 2 / h**2
        if i > 0: M[i, i - 1] = -1 / h**2
        if i < N: M[i, i + 1] = -1 / h**2
    M[0, 1] = M[N, N - 1] = -2 / h**2
    M[0, 0] += 2 * beta / h
    M[N, N] += 2 * beta / h
    w = np.sort(np.linalg.eigvals(M).real)
    return w[:k]

worst = 0.0
for beta in (0.7, 5.0):
    ref = fd_eigs(beta, N=1500)
    for m in range(6):
        lo, hi = q_pos(m, 1, beta)
        worst = max(worst, abs(float(hi) ** 2 - ref[m]) / (1 + abs(ref[m])))
for B in (0.5, 1.5, 2.0, 3.0, 9.0):
    ref = fd_eigs(-B, N=1500)
    for n in range(6):
        lo, hi = rho_neg(n, B)
        worst = max(worst, abs(float(hi) - ref[n]) / (1 + abs(ref[n])))
print("largest relative deviation from finite differences:", worst)

def tilde(w, B):
    H = C2 = 0.0
    n = 0
    while True:
        r = float(rho_neg(n, B)[1])
        if r > w * w: break
        v = math.sqrt(w * w - r)
        H += v
        C2 += 2 * math.atan(B / v) if v > 0 else math.pi
        n += 1
    return H - w * w / 4 - B / 2, H + C2 - w * w / 4 - B

random.seed(1)
mD = mE = math.inf
for _ in range(20000):
    w = random.uniform(0, 300)
    B = random.uniform(0, 2 * w + 4 * math.pi)
    if w >= 45 and B <= w: continue
    if w <= 1 and B <= 1: continue
    d, e = tilde(w, B)
    mD, mE = min(mD, d), min(mE, e)
print("sampled minima of Dtilde, Etilde_1:", mD, mE)
