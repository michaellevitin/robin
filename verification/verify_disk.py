"""Finite verification for the disk (nonnegative Robin parameter).

Claim (Proposition S2.15 of the supplement).  With K = 1 000 211 and N_* the
parameter-free counting function of the supplement,
    N_*(4k - 1/4) >= k + 1          for every integer 2 <= k < K,
and hence N_*(E) - E/4 >= 1/16 for 31/4 <= E <= 4K - 1/4.

Method.  Zeros of Bessel functions are counted from below by the number of
negative backward pivots of finite Jacobi blocks.  The pivots are enclosed
between integers (scaled by 2^44) using floor division only, and the run
stops with an error if an enclosure contains zero, if a count does not
advance, or if the run does not end at K after 7313 steps.

Requires Python 3.8+ and the standard library only.

Usage:  python verify_disk.py
"""
from math import isqrt

SCALE = 1 << 44


def negative_pivots(v, first):
    """Enclose the backward pivots of the block with diagonal first,...,end."""
    end = isqrt(v // 4) + 80
    lower = upper = end * SCALE
    numerator = v * (SCALE**2 // 16)
    for i in range(end - 1, first - 1, -1):
        lower, upper = (i*SCALE + (-numerator)//lower,
                        i*SCALE - numerator//upper)
        if lower <= 0 <= upper:
            raise ArithmeticError(("unresolved pivot", v, i))
        if upper < 0:
            yield i


def verify():
    k, steps = 2, 0
    shifted_steps = []
    while k < 1_000_000:
        v = 16*k - 1
        count = 1 + sum(2*i + (i >= 2) for i in negative_pivots(v, 1))
        if count <= k:
            count = 1 + sum(1 for _ in negative_pivots(v, 2))
            for m in range(1, isqrt(4*k) + 4):
                count += 2*sum(1 for _ in negative_pivots(v + 8*m, m))
            shifted_steps.append(k)
        if count <= k:
            raise ArithmeticError(("insufficient count", k, count))
        k, steps = count, steps + 1
    if (k, steps) != (1_000_211, 7313):
        raise ArithmeticError(("unexpected endpoint", k, steps))
    print("steps", steps, "last k", k)
    print("shifted steps", shifted_steps)


if __name__ == "__main__":
    verify()
