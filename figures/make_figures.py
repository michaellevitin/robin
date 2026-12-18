"""Figures for the main paper (illustrative; not used in any proof).

Requires NumPy, SciPy and Matplotlib.

Usage:  python make_figures.py
"""
import math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.special import jv, jvp, iv, ivp, jn_zeros
from scipy.optimize import brentq

plt.rcParams.update({"font.size": 9, "mathtext.fontset": "cm"})
PI = math.pi
# optimal constant for k = 1, 2 on simply connected planar domains
JCONST = PI * (jn_zeros(0, 1)[0] ** 2 - 2)

# ---------------- one-dimensional Robin eigenvalues on (0,1) ----------------
def interval_eigs(beta, count):
    out = []
    if beta >= 0:
        for m in range(count):
            if beta == 0:
                out.append((m * PI) ** 2); continue
            f = lambda q: q + 2 * math.atan(q / beta) - (m + 1) * PI
            out.append(brentq(f, m * PI, (m + 1) * PI) ** 2)
        return out
    B = -beta
    out.append(-brentq(lambda k: k * math.tanh(k / 2) - B, 1e-12, B + 3) ** 2)
    if B > 2:
        out.append(-brentq(lambda k: k / math.tanh(k / 2) - B, 1e-9, B + 3) ** 2)
        start = 2
    else:
        start = 1
    for n in range(start, count):
        f = lambda q: q + 2 * math.atan(B / q) - n * PI
        lo = math.sqrt(max(2 * B - B * B, 0.0)) + 1e-12 if n == 1 else (n - 1) * PI
        out.append(brentq(f, lo, n * PI) ** 2)
    return out

def square_eigs(alpha, count):
    e = interval_eigs(alpha / 4.0, count + 2)
    return sorted(a + b for a in e for b in e)[:count]

# ---------------- unit disk ----------------
def disk_eigs(alpha, count, xmax=9.0):
    beta = alpha / (2 * PI)
    vals = []
    xs = np.linspace(1e-6, xmax, 3000)
    for m in range(0, 12):
        mult = 1 if m == 0 else 2
        if beta < -m:      # one negative eigenvalue in this mode
            B = -beta
            g = lambda k: k * ivp(m, k) / iv(m, k) - B
            k = brentq(g, 1e-9, B + m + 5)
            vals += [-k * k] * mult
        if beta == -m:     # zero eigenvalue, eigenfunction r^m
            vals += [0.0] * mult
        f = lambda x: x * jvp(m, x) + beta * jv(m, x)
        fx = f(xs)
        for i in np.where(fx[:-1] * fx[1:] < 0)[0]:
            r = brentq(f, xs[i], xs[i + 1])
            vals += [r * r] * mult
    return sorted(vals)[:count]

def pi_label(t):
    """Label for the tick at t*pi, t an integer."""
    if t == 0: return r"$0$"
    return (r"$-" if t < 0 else r"$") + (str(abs(t)) if abs(t) != 1 else "") + r"\pi$"

def fig_curves(path, K=6):
    """Curve k and its bounds share a colour: dashed level 4 pi k
    (conjectured bound), dotted level 8 pi k (bound valid for all domains),
    dash-dotted level k J, k = 1, 2 (sharp bound for simply connected
    domains)."""
    alphas = np.linspace(-15.0, 40.0, 441)
    cols = ["k", "C0", "C1", "C2", "C3", "C4"]
    ymax = 70
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.4), sharey=True)
    for ax, eigs, area in ((axes[0], disk_eigs, PI), (axes[1], square_eigs, 1.0)):
        Y = np.array([[area * l - a for l in eigs(a, K)] for a in alphas])
        for k in range(K):
            ax.axhline(4 * PI * k, color=cols[k], lw=0.9, ls=(0, (5, 3)), zorder=1)
        for k in range(1, K):
            if 8 * PI * k < ymax:
                ax.axhline(8 * PI * k, color=cols[k], lw=1.6, ls=(0, (1, 2.5)), zorder=2)
        for k in (1, 2):
            ax.axhline(JCONST * k, color=cols[k], lw=0.9, ls=(0, (6, 2, 1, 2)), zorder=2)
        # coinciding curves (multiple eigenvalues) are shown in alternating colours
        for k in reversed(range(K)):
            ax.plot(alphas, Y[:, k], color=cols[k], lw=1.5, zorder=3)
        for k in range(K):
            ax.plot(alphas, Y[:, k], color=cols[k], lw=1.5, ls=(0, (7, 7)), zorder=4)
        ax.set_xlim(alphas[0], alphas[-1]); ax.set_ylim(-25, ymax)
        ax.set_xlabel(r"$\alpha$")
    axes[0].set_ylabel(r"$|\Omega|\lambda_k(\Omega,\alpha/|\partial\Omega|)-\alpha$")
    fig.tight_layout(); fig.savefig(path); plt.close(fig)

def fig_curves_alt(path, K=6):
    """Cleaner version of fig_curves: one curve per group of coinciding
    eigenvalues, drawn in the colour of its highest index and labelled by its
    indices (each index in its own colour); dashed levels 4 pi k and dotted
    levels k J, k = 1..5 (plus the dashed level 0), in the colour of index k.
    The axis is marked in steps of 4 pi (left edge) and at k J (right edge,
    since k J is too close to 4 pi k for the labels to share an edge)."""
    from matplotlib.offsetbox import AnnotationBbox, HPacker, TextArea
    alphas = np.linspace(-15.0, 40.0, 441)
    cols = ["C5", "C0", "C1", "C2", "C3", "C4"]   # colour of index k
    ymin, ymax = -25, 70
    # (indices of the group, alpha at which the label is anchored, vertical
    #  offset in points). All anchors are on decreasing parts of the curves:
    #  a label above is anchored by its lower left corner and a label below by
    #  its upper right corner, so that it hugs the curve without crossing it.
    #  The positions are chosen so that no label touches a level line.
    spec = {
        "disk":   [((0,), 24, 2), ((1, 2), 16, -2), ((3, 4), 21, -2), ((5,), 30, 2)],
        "square": [((0,), 24, 2), ((1, 2), 16, -2), ((3,), 25, -2), ((4, 5), 24, 2)],
    }
    def label(ks):
        parts = [TextArea(r"$k=$", textprops=dict(color="k", fontsize=9))]
        for n, k in enumerate(ks):
            if n:
                parts.append(TextArea(r"$,$", textprops=dict(color="k", fontsize=9)))
            parts.append(TextArea(r"$%d$" % k, textprops=dict(color=cols[k], fontsize=9)))
        return HPacker(children=parts, align="baseline", pad=0, sep=1)
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.4), sharey=True)
    for ax, name, eigs, area in ((axes[0], "disk", disk_eigs, PI),
                                 (axes[1], "square", square_eigs, 1.0)):
        Y = np.array([[area * l - a for l in eigs(a, K)] for a in alphas])
        for k in range(K):
            ax.axhline(4 * PI * k, color=cols[k], lw=0.9, ls=(0, (5, 3)), zorder=1)
        for k in range(1, K):
            ax.axhline(JCONST * k, color=cols[k], lw=1.4, ls=(0, (1, 2.5)), zorder=2)
        for ks, a0, dy in spec[name]:
            k = ks[-1]
            ax.plot(alphas, Y[:, k], color=cols[k], lw=1.5, zorder=3)
            y0 = float(np.interp(a0, alphas, Y[:, k]))
            ax.add_artist(AnnotationBbox(
                label(ks), (a0, y0), xybox=(0, dy), boxcoords="offset points",
                box_alignment=(0.0, 0.0) if dy > 0 else (1.0, 1.0), frameon=False,
                pad=0, zorder=5))
        ax.set_xlim(alphas[0], alphas[-1]); ax.set_ylim(ymin, ymax)
        ax.set_xlabel(r"$\alpha$")
    axes[0].set_ylabel(r"$|\Omega|\lambda_k(\Omega,\alpha/|\partial\Omega|)-\alpha$")
    ts = [t for t in range(-40, 41, 4) if ymin <= t * PI <= ymax]
    axes[0].set_yticks([t * PI for t in ts])
    axes[0].set_yticklabels([pi_label(t) for t in ts])
    right = axes[1].twinx()
    right.set_ylim(ymin, ymax)
    right.set_yticks([JCONST * k for k in range(1, K)])
    right.set_yticklabels([r"$\mathcal{J}$"] + [r"$%d\mathcal{J}$" % k for k in range(2, K)])
    fig.tight_layout(); fig.savefig(path); plt.close(fig)

def fig_known(path, K=5):
    """Known cases of the conjectured bound for simply connected planar
    domains: all alpha for k = 0, 1, 2; -4 pi k <= alpha <= -2 pi k for
    k >= 3 (Hersch-Payne-Schiffer); alpha = 0 for all k (Neumann)."""
    fig, ax = plt.subplots(figsize=(5.6, 2.4))
    lo, hi = -22 * PI, 6 * PI
    for k in range(K + 1):
        ax.plot([lo, hi], [k, k], color="0.8", lw=0.6, zorder=1)
    for k in range(0, 3):
        ax.plot([lo, hi], [k, k], color="k", lw=2.6, solid_capstyle="butt", zorder=2)
    for k in range(3, K + 1):
        ax.plot([-4 * PI * k, -2 * PI * k], [k, k], color="k", lw=2.6,
                solid_capstyle="butt", zorder=2)
    ax.plot([0] * (K - 2), list(range(3, K + 1)), "o", color="k", ms=4, zorder=3)
    ticks = list(range(-22, 7, 4))
    ax.set_xticks([t * PI for t in ticks]); ax.set_xticklabels([pi_label(t) for t in ticks])
    ax.set_yticks(range(K + 1))
    ax.set_xlim(lo, hi); ax.set_ylim(-0.5, K + 0.5)
    ax.set_xlabel(r"$\alpha$"); ax.set_ylabel(r"$k$")
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    fig.tight_layout(); fig.savefig(path); plt.close(fig)

if __name__ == "__main__":
    fig_known("fig_known.pdf")
    fig_curves("fig_curves.pdf")
    fig_curves_alt("fig_curves_alt.pdf")
    # consistency check of the data against the proved bounds
    worst = -1e9
    worst_low = -1e9
    for a in np.linspace(-15, 40, 111):
        for eigs, area in ((disk_eigs, PI), (square_eigs, 1.0)):
            for k, l in enumerate(eigs(a, 6)):
                worst = max(worst, area * l - a - 4 * PI * k)
                if k in (1, 2):
                    worst_low = max(worst_low, area * l - a - JCONST * k)
    print("max of |Omega| lambda_k - alpha - 4 pi k over the plotted data:", worst)
    print("max of |Omega| lambda_k - alpha - k J over the plotted data, k = 1, 2:", worst_low)
