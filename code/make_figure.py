"""Figure 1: chords, turns, detours and a shared midpoint (schematic, drawn in a plane)."""

from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"font.family": "serif", "font.serif": ["Times New Roman", "Times", "STIXGeneral"],
                     "mathtext.fontset": "stix", "font.size": 12})
PATH, CHORD, DETOUR = "#1f1f1f", "#c0392b", "#2471a3"


def lattice(ax, xs, ys):
    for x in xs:
        ax.plot([x, x], [ys[0], ys[-1]], color="0.91", lw=0.8, zorder=0)
    for y in ys:
        ax.plot([xs[0], xs[-1]], [y, y], color="0.91", lw=0.8, zorder=0)
    ax.set_xlim(xs[0] - 0.45, xs[-1] + 0.45); ax.set_ylim(ys[0] - 0.45, ys[-1] + 0.45)
    ax.set_aspect("equal"); ax.axis("off")


def walk(ax, pts, offsets):
    ax.plot(*zip(*pts), color=PATH, lw=2.4, zorder=3, solid_capstyle="round")
    ax.scatter(*zip(*pts), s=28, color=PATH, zorder=4)
    for i, off in enumerate(offsets):
        if off:
            ax.annotate(f"$v_{{{i}}}$", pts[i], xytext=off, textcoords="offset points",
                        fontsize=10.5, ha="center", va="center")


def midpoint(ax, w, off):
    ax.scatter([w[0]], [w[1]], s=50, facecolor="white", edgecolor=DETOUR, lw=1.7, zorder=5)
    ax.annotate("$w$", w, xytext=off, textcoords="offset points", color=DETOUR, fontsize=12,
                ha="center", va="center")


def dotted(ax, p, q):
    ax.plot([p[0], q[0]], [p[1], q[1]], color=DETOUR, lw=2.0, ls=(0, (1, 1.6)), zorder=2)


fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 2.5), gridspec_kw={"wspace": 0.06, "width_ratios": [5, 6]})

# (a) a chord {v0,v3} and the detour of the turn (v3,v4,v5) through the midpoint w
pts = [(0, 1), (0, 0), (1, 0), (1, 1), (2, 1), (2, 2), (3, 2), (4, 2)]
lattice(a, range(-1, 5), range(-1, 4))
walk(a, pts, [(-13, 0), (-13, 0), (0, -13), (11, -9), (12, -6), (0, 12), (0, 12), (0, 12)])
a.plot([0, 1], [1, 1], color=CHORD, lw=2.2, ls=(0, (3, 2)), zorder=2)
a.text(0.5, 0.42, "chord", color=CHORD, fontsize=10.5, ha="center")
w = (1, 2)
dotted(a, pts[3], w); dotted(a, w, pts[5])
midpoint(a, w, (-11, 9))
a.text(0.3, 1.45, "detour", color=DETOUR, fontsize=10.5, ha="center")
a.text(0.0, 0.97, "(a)", fontsize=13, transform=a.transAxes, va="top")

# (b) two turns, (v1,v2,v3) and (v3,v4,v5), sharing the external midpoint w
pts = [(-2, 0), (-1, 0), (-1, 1), (0, 1), (1, 1), (1, 0), (2, 0)]
lattice(b, range(-3, 4), range(-1, 4))
walk(b, pts, [(0, -13), (0, -13), (-12, 7), (0, 12), (12, 7), (0, -13), (0, -13)])
w = (0, 0)
for v in (pts[1], pts[3], pts[5]):
    dotted(b, v, w)
midpoint(b, w, (9, 9))
b.text(0, 1.75, "$d_w=3,\\ r_w=2$", fontsize=10.5, ha="center", color=DETOUR)
b.text(0.0, 0.97, "(b)", fontsize=13, transform=b.transAxes, va="top")

out = Path(__file__).resolve().parents[1] / "paper" / "fig_local_constraints.pdf"
fig.savefig(out, bbox_inches="tight")
print(f"wrote {out.name}")
