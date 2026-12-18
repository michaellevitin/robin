"""Finite verification for rectangles with negative Robin parameter
(Lemma SD.15 of the supplement, outside the corner treated analytically).

Claim.  Let beta = -B < 0 and omega > 0 satisfy
    0 < omega < 300,   0 < B < 2 omega + 4 pi,
and B > omega if omega >= 45.  Then
    Dtilde(omega, beta)  = Htilde - omega^2/4 - B/2            >= 0,
    Etilde_1(omega, beta) = Htilde + pi Ctilde - omega^2/4 - B  >= 0,
where, with rho_n the Robin eigenvalues of (0, 1) and
v_n = sqrt(omega^2 - rho_n),
    Htilde = sum_{rho_n <= omega^2} v_n,
    pi Ctilde = 2 sum_{rho_n <= omega^2} arctan(B / v_n).

Method.  On a box [w0, w1] x [B0, B1] we use that rho_n decreases in B:
    v_n >= sqrt(w0^2 - rho_n(B0)),   v_n <= sqrt(w1^2 - rho_n(B1)),
and keep only the modes with rho_n(B0) <= w0^2, which are present throughout
the box.  All omitted terms are nonnegative, so the bounds remain valid at
the thresholds where a new mode enters (where Etilde_1 jumps upwards).
The corner 0 < omega <= 1, 0 < B <= 1 is excluded: there both inequalities
are proved analytically.

Usage:  python verify_rectangles_neg.py [--wmin a --wmax b] [--output FILE]
"""
import argparse
import json
import math
import time

from robin_intervals import A, certainly_positive, lower_float, rho_neg

MAX_DEPTH = 40
FOUR_PI_UP = 12.566370614359174     # > 4 pi
W_STEP, B_STEP = 1.0, 2.0


def outside(w0, w1, B0, B1):
    """True if the closed box does not meet the region of the claim."""
    if B0 >= 2.0 * w1 + FOUR_PI_UP:
        return True
    if w0 >= 45.0 and B1 <= w0:
        return True
    if w1 <= 1.0 and B1 <= 1.0:
        return True          # analytic corner
    return False


def bounds(w0, w1, B0, B1):
    """Certified lower bounds for Dtilde and Etilde_1 on the box."""
    W0sq, W1sq = A(w0) ** 2, A(w1) ** 2
    H = A(0)
    C2 = A(0)
    n = 0
    while True:
        up = rho_neg(n, B0)[1]          # rho_n(B) <= up on the box
        d = W0sq - up
        if not certainly_positive(d):
            break                       # omitted terms are nonnegative
        w = d.sqrt()
        H += w
        if B0 > 0:
            vup = (W1sq - rho_neg(n, B1)[0]).sqrt()
            C2 += 2 * (A(B0) / vup).atan()
        n += 1
    base = H - W1sq / 4
    return base - A(B1) / 2, base + C2 - A(B1)


def run(wmin, wmax):
    stack = []
    w = wmin
    while w < wmax:
        Bmax = 2.0 * (w + W_STEP) + FOUR_PI_UP
        B = 0.0
        while B < Bmax:
            stack.append((w, w + W_STEP, B, B + B_STEP, 0))
            B += B_STEP
        w += W_STEP
    boxes, mD, mE = 0, math.inf, math.inf
    while stack:
        w0, w1, B0, B1, depth = stack.pop()
        if outside(w0, w1, B0, B1):
            continue
        ok = False
        corner_split = w1 <= 1.0 and B0 < 1.0 < B1
        if not corner_split:
            # clip the box to the region of the claim
            c0 = max(B0, w0) if w0 >= 45.0 else B0
            c1 = min(B1, 2.0 * w1 + FOUR_PI_UP)
            d, e = bounds(w0, w1, c0, c1)
            ok = certainly_positive(d) and certainly_positive(e)
        if ok:
            boxes += 1
            mD = min(mD, lower_float(d))
            mE = min(mE, lower_float(e))
            continue
        if depth >= MAX_DEPTH:
            raise ArithmeticError(("unresolved box", w0, w1, B0, B1))
        # split the side responsible for the larger loss
        if w1 * (w1 - w0) / 2.0 >= (B1 - B0) and not corner_split:
            mid = 0.5 * (w0 + w1)
            stack.append((mid, w1, B0, B1, depth + 1))
            stack.append((w0, mid, B0, B1, depth + 1))
        else:
            mid = 0.5 * (B0 + B1)
            stack.append((w0, w1, mid, B1, depth + 1))
            stack.append((w0, w1, B0, mid, depth + 1))
    return {"omega_range": [wmin, wmax], "boxes": boxes,
            "Dtilde_margin_greater_than": mD,
            "Etilde1_margin_greater_than": mE}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--wmin", type=float, default=0.0)
    ap.add_argument("--wmax", type=float, default=300.0)
    ap.add_argument("--output")
    args = ap.parse_args()
    t0 = time.time()
    result = run(args.wmin, args.wmax)
    result["seconds"] = round(time.time() - t0, 1)
    print(result)
    if args.output:
        with open(args.output, "w") as fh:
            json.dump(result, fh, indent=2)
    print("all checks passed")


if __name__ == "__main__":
    main()
