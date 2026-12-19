# Figure for the three-dimensional counterexample (no text in the picture).
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Circle, Ellipse, Rectangle
from matplotlib.colors import LinearSegmentedColormap

face  = "#a9cdd2"   # cut face
side  = "#4a8794"   # right face
bott  = "#6aa3ad"   # bottom face
dark  = "#1f4f5c"   # cavities and channels
edge  = "#1c3d47"

fig = plt.figure(figsize=(9.0, 4.6))
ax = fig.add_axes([0.0, 0.0, 0.66, 1.0]); ax2 = fig.add_axes([0.72, 0.0, 0.26, 1.0])
for a in (ax, ax2):
    a.set_aspect("equal"); a.axis("off")

# ---------------- left: cutaway seen from below ----------------
W, H = 4.0, 4.0
d = np.array([1.35, -0.95])            # image of the depth direction
P = lambda x, z, y=0.0: np.array([x, z]) + y*d
ax.add_patch(Polygon([P(0,0), P(W,0), P(W,0,1), P(0,0,1)], fc=bott, ec=edge, lw=0.8, zorder=1))
ax.add_patch(Polygon([P(W,0), P(W,H), P(W,H,1), P(W,0,1)], fc=side, ec=edge, lw=0.8, zorder=1))
ax.add_patch(Rectangle((0,0), W, H, fc=face, ec=edge, lw=0.8, zorder=2))

rng = np.random.default_rng(3)
cols = (np.arange(4)+0.5)*W/4
rows = (np.arange(4)+0.5)*H/4
cmap = LinearSegmentedColormap.from_list("cav", ["#12333d", "#2c6877", "#5b9aa6"])
tw = 0.075                              # half-width of a channel
yy, xx = np.mgrid[-1:1:200j, -1:1:200j]
shade = np.clip(0.5 + 0.45*(xx - yy)/np.sqrt(2) - 0.25*(xx**2+yy**2), 0, 1)
for x in cols:
    radii = 0.27 + 0.07*rng.random(4)
    ax.add_patch(Rectangle((x-tw, 0), 2*tw, rows[-1], fc=dark, ec="none", zorder=3))
    for z, r in zip(rows, radii):
        im = ax.imshow(shade, extent=(x-r, x+r, z-r, z+r), cmap=cmap, vmin=0, vmax=1, zorder=4, interpolation="bilinear")
        c = Circle((x, z), r, fc="none", ec=edge, lw=0.6, zorder=5)
        ax.add_patch(c); im.set_clip_path(c)
# openings in the bottom face (rows behind the cut)
for y in (0.25, 0.5, 0.75):
    for x in cols:
        c = P(x, 0, y)
        ax.add_patch(Ellipse(c, 0.24, 0.085, angle=-8, fc=dark, ec="none", zorder=3))
ax.set_xlim(-0.15, W+d[0]+0.15); ax.set_ylim(d[1]-0.15, H+0.15)

# ---------------- right: section through one column ----------------
w, Hh = 1.5, 6.0
ax2.add_patch(Rectangle((0,0), w, Hh, fc=face, ec="none", zorder=1))
zc = (np.arange(4)+0.5)*Hh/4.3 + 0.25
rr = [0.44, 0.40, 0.46, 0.41]
t2 = 0.06
ax2.add_patch(Rectangle((w/2-t2, -0.02), 2*t2, zc[-1]+0.02, fc="white", ec="none", zorder=2))
for z, r in zip(zc, rr):
    ax2.add_patch(Circle((w/2, z), r, fc="white", ec="none", zorder=3))
# outline of the solid part
th = np.linspace(0, 2*np.pi, 400)
def outline():
    pts = []
    # go up the left side of the channel/cavities, down the right side
    for sgn in (-1, 1):
        zz = np.linspace(0, zc[-1]+rr[-1], 3000)
        rad = np.zeros_like(zz)
        rad[zz <= zc[-1]] = t2
        for z, r in zip(zc, rr):
            m = np.abs(zz-z) <= r
            rad[m] = np.maximum(rad[m], np.sqrt(r*r-(zz[m]-z)**2))
        xs = w/2 + sgn*rad
        pts.append(np.c_[xs, zz] if sgn < 0 else np.c_[xs, zz][::-1])
    return np.vstack(pts)
o = outline()
ax2.plot(o[:,0], o[:,1], color=edge, lw=0.8, zorder=4)
ax2.plot([0, w/2-t2], [0,0], color=edge, lw=0.8); ax2.plot([w/2+t2, w], [0,0], color=edge, lw=0.8)
ax2.plot([0, w], [Hh, Hh], color=edge, lw=0.8)
ax2.plot([0,0], [0,Hh], color=edge, lw=0.6, ls=(0,(3,2))); ax2.plot([w,w], [0,Hh], color=edge, lw=0.6, ls=(0,(3,2)))
ax2.set_xlim(-0.2, w+0.2); ax2.set_ylim(-0.3, Hh+0.3)
fig.savefig("fig_domain.pdf", bbox_inches="tight", pad_inches=0.02)
fig.savefig("fig_domain.png", dpi=110, bbox_inches="tight", pad_inches=0.02)
