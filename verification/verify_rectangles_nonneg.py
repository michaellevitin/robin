"""Finite verifications for rectangles with nonnegative Robin parameter
(Lemma SD.6 and the compact range of Section SD.1.4 of the supplement).

Part 1 (one-dimensional inequalities, parameter beta >= 0):
    (D)   D(q_j(beta), beta)  >= q_j(beta) / 10   for 1 <= j <= 12,
    (E6)  E_6(q_j(beta), beta) >= 0               for 1 <= j <= 5,
    (E1)  E_1(q_j(beta), beta) >= 0               for 6 <= j <= 31,
    (E2)  E_6(2, beta)        >= 0                for 0 <= beta <= 2,
on the finite beta-ranges specified in the text (beyond them the
inequalities are proved analytically).

Part 2 (compact range): for 1 <= ell <= 6, 0 <= beta <= 44 and every k >= 1
whose target  4 pi k / ell + 2 beta (1 + 1/ell)  is below (7 pi)^2,
    lambda_k((0, ell) x (0, 1), beta) <= 4 pi k / ell + 2 beta (1 + 1/ell).

Every accepted cell or box has a strictly positive lower bound for the
relevant difference, evaluated in Arb ball arithmetic.

Usage:  python verify_rectangles_nonneg.py [--part 1|2] [--output FILE]
"""
import argparse
import json
import math
import time
from fractions import Fraction

from robin_intervals import A, PI, certainly_positive, lower_float, q_pos

MAX_DEPTH = 60


# ---------------------------------------------------------------------------
# Part 1
# ---------------------------------------------------------------------------
def crossing_data(j, u, v):
    """L <= q_j(u)^2,  U >= q_j(v)^2,  and w_m <= sqrt(q_j(s)^2 - q_m(s)^2)
    for all u <= s <= v and m < j (w_m may be None, meaning zero)."""
    L = q_pos(j, 1, u)[0] ** 2
    U = q_pos(j, 1, v)[1] ** 2
    ws = []
    for m in range(j):
        Um = q_pos(m, 1, v)[1] ** 2
        d = L - Um
        ws.append(d.sqrt() if certainly_positive(d) else None)
    return L, U, ws


def bound_D(j, u, v):
    L, U, ws = crossing_data(j, u, v)
    total = sum((w for w in ws if w is not None), A(0))
    return total - U / 4 + A(u) / 2 - U.sqrt() / 10


def bound_E(r, j, u, v):
    L, U, ws = crossing_data(j, u, v)
    total = A(0)
    penalty = A(0)
    for w in ws:
        if w is None:
            penalty += PI
        else:
            total += w
            penalty += 2 * (A(v) / w).atan()
    return r * total - penalty - PI - r * U / 4 + A(u) * (r + 1) / 2


def bound_E6_at_2(u, v):
    U0 = q_pos(0, 1, v)[1] ** 2
    d = 4 - U0
    if not certainly_positive(d):
        return A(-1)
    w = d.sqrt()
    return 6 * w - 2 * (A(v) / w).atan() - 6 + A(u) * 7 / 2


def adaptive_1d(bound, lo, hi):
    """Cover [lo, hi] by cells on which `bound` is certified positive."""
    stack = [(float(lo), float(hi), 0)]
    cells, margin = 0, math.inf
    while stack:
        u, v, depth = stack.pop()
        b = bound(u, v)
        if certainly_positive(b):
            cells += 1
            margin = min(margin, lower_float(b))
        else:
            if depth >= MAX_DEPTH:
                raise ArithmeticError(("unresolved cell", u, v))
            mid = 0.5 * (u + v)
            stack.append((mid, v, depth + 1))
            stack.append((u, mid, depth + 1))
    return cells, margin


def cutoff_D(j):
    P = Fraction(22 * (j + 1), 7)
    return math.ceil(P * P / 2 + P / 5)


def cutoff_E(r, j):
    P = Fraction(22 * (j + 1), 7)
    return math.ceil(2 * (P + r * P * P / 4) / (r + 1)) + 1


def part1():
    out = {}
    cells, margin = 0, math.inf
    for j in range(1, 13):
        c, m = adaptive_1d(lambda u, v: bound_D(j, u, v), 0, cutoff_D(j))
        cells += c
        margin = min(margin, m)
    out["D"] = {"cells": cells, "margin_greater_than": margin}

    cells, margin = 0, math.inf
    for j in range(1, 6):
        c, m = adaptive_1d(lambda u, v: bound_E(6, j, u, v), 0, cutoff_E(6, j))
        cells += c
        margin = min(margin, m)
    c, m = adaptive_1d(bound_E6_at_2, 0, 2)
    out["E6"] = {"cells": cells + c, "margin_greater_than": min(margin, m)}

    cells, margin = 0, math.inf
    for j in range(6, 32):
        c, m = adaptive_1d(lambda u, v: bound_E(1, j, u, v), 0, cutoff_E(1, j))
        cells += c
        margin = min(margin, m)
    out["E1"] = {"cells": cells, "margin_greater_than": margin}
    return out


# ---------------------------------------------------------------------------
# Part 2
# ---------------------------------------------------------------------------
T2 = (7 * PI) ** 2          # (7 pi)^2
T2_FLOAT = (7 * math.pi) ** 2 + 1.0


def box_margin(l0, l1, b0, b1):
    """Certified lower bound for min_k (b_k(Q) - U_k(Q)) over the indices k
    that are not covered analytically, or None if the box is not accepted."""
    # upper bounds for the separated eigenvalues at (ell_-, beta_+)
    longs, m = [], 0
    while True:
        hi = q_pos(m, l0, b1)[1]
        if float(hi) ** 2 > T2_FLOAT:
            break
        longs.append(hi ** 2)
        m += 1
    trans, n = [], 0
    while True:
        hi = q_pos(n, 1, b1)[1]
        if float(hi) ** 2 > T2_FLOAT:
            break
        trans.append(hi ** 2)
        n += 1
    sums = [x + y for x in longs for y in trans]
    sums.sort(key=float)
    L1, B0 = A(l1), A(b0)
    shift = 2 * B0 * (1 + 1 / L1)
    margin = math.inf
    k = 1
    while True:
        bk = 4 * PI * k / L1 + shift
        if bool(bk >= T2):
            break                      # covered by the analytic reduction
        if k >= len(sums):
            return None
        d = bk - sums[k]
        # sums[i] < b_i for all 1 <= i <= k, sums[0] < b_1, and b_i <= b_k,
        # so at least k + 1 eigenvalues are below b_k
        if not certainly_positive(d):
            return None
        if k == 1 and not certainly_positive(bk - sums[0]):
            return None
        margin = min(margin, lower_float(d))
        k += 1
    return margin


def part2():
    stack = [(1.0, 6.0, 0.0, 44.0, 0)]
    boxes, margin = 0, math.inf
    while stack:
        l0, l1, b0, b1, depth = stack.pop()
        res = box_margin(l0, l1, b0, b1)
        if res is not None:
            boxes += 1
            margin = min(margin, res)
            continue
        if depth >= MAX_DEPTH:
            raise ArithmeticError(("unresolved box", l0, l1, b0, b1))
        if (l1 - l0) / 5.0 >= (b1 - b0) / 44.0:
            mid = 0.5 * (l0 + l1)
            stack.append((mid, l1, b0, b1, depth + 1))
            stack.append((l0, mid, b0, b1, depth + 1))
        else:
            mid = 0.5 * (b0 + b1)
            stack.append((l0, l1, mid, b1, depth + 1))
            stack.append((l0, l1, b0, mid, depth + 1))
    return {"boxes": boxes, "margin_greater_than": margin}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", type=int, choices=[1, 2])
    ap.add_argument("--output")
    args = ap.parse_args()
    result = {}
    t0 = time.time()
    if args.part in (None, 1):
        result["one_dimensional"] = part1()
        print("part 1:", result["one_dimensional"], flush=True)
    if args.part in (None, 2):
        result["compact_range"] = part2()
        print("part 2:", result["compact_range"], flush=True)
    result["seconds"] = round(time.time() - t0, 1)
    if args.output:
        with open(args.output, "w") as fh:
            json.dump(result, fh, indent=2)
    print("all checks passed")


if __name__ == "__main__":
    main()
