"""Shared rigorous tools for the rectangle verifications.

All certified statements are made with Arb ball arithmetic (python-flint).
Binary64 floats are used only (a) as exact dyadic parameter values and
(b) to guess roots; every guessed root is turned into a bracket whose two
endpoints are checked with Arb before it is used.

Requires: Python 3.8+, python-flint.
"""
import math
from flint import arb, ctx

ctx.prec = 80
PI = arb.pi()


def A(x):
    """Exact Arb value of an int or a binary64 float."""
    return arb(x)


def certainly_positive(x):
    return bool(x > 0)


def certainly_negative(x):
    return bool(x < 0)


def lower_float(x):
    """A float not exceeding the lower endpoint of the ball x (for reports)."""
    return math.nextafter(float(x.lower()), -math.inf)


def bracket(sign_fn, guess, floor=0.0, rel=1e-12):
    """Return exact floats lo < root < hi for the unique sign change of sign_fn.

    sign_fn(q) must return an Arb value that is negative for floor < q < root
    and positive for q > root.  `guess` is an uncertified approximation.
    """
    eps = max(abs(guess) * rel, 1e-14)
    for _ in range(60):
        lo = guess - eps
        hi = guess + eps
        ok_hi = certainly_positive(sign_fn(A(hi)))
        if lo <= floor:
            lo, ok_lo = floor, True
        else:
            ok_lo = certainly_negative(sign_fn(A(lo)))
        if ok_hi and ok_lo:
            return lo, hi
        eps *= 4.0
    raise ArithmeticError(("root bracket failed", guess))


def bisect_float(f, lo, hi, iters=200):
    """Uncertified float bisection for an increasing sign change of f."""
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        if mid == lo or mid == hi:
            break
        if f(mid) < 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


# ---------------------------------------------------------------------------
# Robin problem on (0, a) with parameter beta >= 0.
# Frequencies q_m(a, beta), m >= 0:  a q + 2 arctan(q / beta) = (m + 1) pi,
# and q_m(a, 0) = m pi / a.
# ---------------------------------------------------------------------------
_pos_cache = {}


def q_pos(m, a, beta):
    """Certified enclosure (lo, hi), as exact Arb numbers, of q_m(a, beta)."""
    key = (m, a, beta)
    if key in _pos_cache:
        return _pos_cache[key]
    if beta == 0:
        val = PI * m / A(a)
        res = (val.lower(), val.upper())
    else:
        target = (m + 1) * math.pi

        def f(q):
            return a * q + 2.0 * math.atan(q / beta) - target

        guess = bisect_float(f, m * math.pi / a, (m + 1) * math.pi / a)

        def g(q):
            return A(a) * q + 2 * (q / A(beta)).atan() - (m + 1) * PI

        lo, hi = bracket(g, guess)
        res = (A(lo), A(hi))
    _pos_cache[key] = res
    return res


# ---------------------------------------------------------------------------
# Robin problem on (0, 1) with parameter beta = -B < 0.
# Ordered eigenvalues rho_0 < rho_1 <= ... (negative ones included):
#   rho_0 = -kappa_0^2,  kappa_0 tanh(kappa_0 / 2) = B;
#   rho_1 = -kappa_1^2,  kappa_1 coth(kappa_1 / 2) = B   if B > 2,
#   rho_1 = 0 if B = 2,  rho_1 = q_1^2 if B < 2;
#   rho_n = q_n^2 (n >= 2),  q + 2 arctan(B / q) = n pi,
# with (n - 1) pi < q_n < n pi.  For B = 0, rho_n = (n pi)^2.
# ---------------------------------------------------------------------------
_neg_cache = {}


def rho_neg(n, B):
    """Certified enclosure (lo, hi), as Arb numbers, of rho_n for beta = -B."""
    key = (n, B)
    if key in _neg_cache:
        return _neg_cache[key]
    if B == 0:
        val = (PI * n) ** 2
        res = (val.lower(), val.upper())
    elif n == 0:
        def f(k):
            return k * math.tanh(k / 2.0) - B

        guess = bisect_float(f, 0.0, B + 3.0)

        def g(k):
            return k * (k / 2).tanh() - A(B)

        lo, hi = bracket(g, guess)
        res = (-(A(hi) ** 2), -(A(lo) ** 2))
    elif n == 1 and B > 2:
        def f(k):
            return k / math.tanh(k / 2.0) - B if k > 0 else 2.0 - B

        guess = bisect_float(f, 0.0, B + 3.0)

        def g(k):
            return k / (k / 2).tanh() - A(B)

        lo, hi = bracket(g, guess)
        res = (-(A(hi) ** 2), -(A(lo) ** 2))
    elif n == 1 and B == 2:
        res = (A(0), A(0))
    else:
        target = n * math.pi

        def phi(q):
            return q + 2.0 * math.atan(B / q) - target

        # the root lies in ((n-1) pi, n pi); for n = 1 (B < 2) the function
        # is negative on (0, root) and positive beyond it
        lo0 = (n - 1) * math.pi if n >= 2 else 1e-300
        if n == 1:
            # start the float search on the increasing branch
            lo0 = math.sqrt(max(2 * B - B * B, 0.0))
        guess = bisect_float(phi, lo0, n * math.pi)

        def g(q):
            return q + 2 * (A(B) / q).atan() - n * PI

        lo, hi = bracket(g, guess)
        res = (A(lo) ** 2, A(hi) ** 2)
    _neg_cache[key] = res
    return res
