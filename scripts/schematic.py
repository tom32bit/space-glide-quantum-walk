"""
Figure 1 of the paper: schematic overview.

(a) The twist in the boundary condition: an L-site ring closed with the deck
    Sigma = -1 (anti-periodic, a pi flux).
(b) The twist in the symmetry: the glide Gamma (one-site translation and coin
    flip) on the two-site cell; its eigenvalues +-e^{-ik/2} exchange over the
    Brillouin zone (Moebius bundle).
(c) One step of the space-glide walk as an ordinary sequence of coins and
    partial shifts (glide-free form, check E13a).
(d) A domain wall between classes (0,0) and (1,1) binds one mode at
    quasi-energy 0 and one at pi: the two modes of the designed wall of
    Sec. V (check E14a), computed exactly.

Output: figures/fig0_schematic.png
"""

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
FIGURES = ROOT / "figures"

import numpy as np
from scipy.linalg import schur
from matplotlib.patches import FancyArrowPatch, Circle, Rectangle, FancyBboxPatch
from figstyle import plt, C1, C2, C3, INK, INK2, RULE, NEUTRAL
from spaceglide_walker import PI, U_profile

fig = plt.figure(figsize=(7.0, 4.7))
RECT = {"a": [0.0, 0.52, 0.42, 0.44], "b": [0.44, 0.52, 0.56, 0.44],
        "c": [0.0, 0.0, 0.56, 0.47], "d": [0.655, 0.095, 0.33, 0.35]}


def arrow(ax, p, q, col=INK, rad=0.0, lw=1.0, ms=8, style="-|>"):
    ax.add_patch(FancyArrowPatch(p, q, arrowstyle=style, mutation_scale=ms,
                                 lw=lw, color=col, shrinkA=0, shrinkB=0,
                                 connectionstyle=f"arc3,rad={rad}"))


def blank(ax, xlim, ylim):
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.set_aspect("equal")
    ax.axis("off")


# ------------------------------------------------------------------ (a)
ax = fig.add_axes(RECT["a"])
blank(ax, (-1.75, 2.85), (-1.45, 1.55))
ax.set_title("(a) twist in the boundary condition", loc="left", pad=2)
L, R0 = 12, 1.0
ang = PI / 2 - 2 * PI * np.arange(L) / L
pts = np.stack([R0 * np.cos(ang), R0 * np.sin(ang)], 1)
for j in range(L):
    p, q = pts[j], pts[(j + 1) % L]
    if j == L - 1:                                   # the twisted edge
        d = q - p
        n = np.array([-d[1], d[0]]) / np.linalg.norm(d) * 0.09
        for s in (1, -1):
            ax.plot([p[0] + s * n[0], q[0] - s * n[0]],
                    [p[1] + s * n[1], q[1] - s * n[1]], color=C2, lw=1.6)
        mid = (p + q) / 2
        ax.text(mid[0] - 0.45, mid[1] + 0.22, r"$\Sigma=-\mathbb{I}$",
                color=C2, fontsize=8.5, ha="center")
    else:
        ax.plot(*np.stack([p, q]).T, color=INK2, lw=1.0)
ax.scatter(pts[:, 0], pts[:, 1], s=24, color="white", edgecolors=INK,
           linewidths=0.9, zorder=3)
ax.text(0, 0.1, r"$\psi(x+L)=-\psi(x)$", ha="center", va="center",
        fontsize=8.5)
ax.text(0, -0.28, r"$=\pi$ flux", ha="center", va="center", fontsize=8,
        color=INK2)
ax.text(1.3, 0.45, "split-step walk\non a ring", fontsize=8, color=INK2,
        va="center")
ax.text(1.3, -0.55, "bulk invariants\nunchanged\n(Sec. II)", fontsize=8,
        color=INK2, va="center")

# ------------------------------------------------------------------ (b)
ax = fig.add_axes(RECT["b"])
blank(ax, (-0.35, 6.55), (-1.95, 1.75))
ax.set_title("(b) twist in the symmetry", loc="left", pad=2)
xs = np.arange(6) * 0.7 + 0.15
yc = 0.5
ax.plot([xs[0] - 0.3, xs[-1] + 0.3], [yc, yc], color=INK2, lw=0.8, zorder=1)
for j, x in enumerate(xs):
    ax.add_patch(Circle((x, yc), 0.15, facecolor="white" if j % 2 == 0 else NEUTRAL,
                        edgecolor=INK, lw=0.8, zorder=3))
    ax.text(x, yc, "AB"[j % 2], ha="center", va="center", fontsize=7,
            zorder=4)
ax.add_patch(Rectangle((xs[0] - 0.22, yc - 0.26), xs[1] - xs[0] + 0.44, 0.52,
                       fill=False, ec=INK2, lw=0.7, ls="--"))
ax.text(xs[0] - 0.22, yc - 0.36, "unit cell", fontsize=7, color=INK2, va="top")
arrow(ax, (xs[2], yc + 0.22), (xs[3], yc + 0.22), col=C2, rad=-0.7, lw=1.3)
ax.text((xs[2] + xs[3]) / 2, yc + 0.72, r"glide $\Gamma$: shift by one site, flip $\uparrow\leftrightarrow\downarrow$",
        ha="center", fontsize=8, color=C2)
ax.text(1.9, -0.42, r"$\Gamma^2=$ shift by one cell", ha="center", fontsize=8)
ax.text(1.9, -0.82, r"$\Gamma(k)^2=e^{-ik}$", ha="center", fontsize=8.5)
ax.text(1.9, -1.45, "M\u00f6bius bundle: two $\\mathbb{Z}_2$\ninvariants "
        r"$(\zeta_0,\zeta_\pi)$, one per gap", ha="center", va="center",
        fontsize=8)
cx, cy, r = 5.2, -0.55, 0.78
th = np.linspace(0, 2 * PI, 200)
ax.plot(cx + r * np.cos(th), cy + r * np.sin(th), color=RULE, lw=0.8)
kk = np.linspace(0.06, 2 * PI - 0.06, 100)
for sgn, col in ((1, C1), (-1, C3)):
    z = sgn * np.exp(-1j * kk / 2)
    ax.plot(cx + r * z.real, cy + r * z.imag, color=col, lw=1.8)
    zz = sgn * np.exp(-1j * np.array([PI - 0.3, PI + 0.3]) / 2)
    arrow(ax, (cx + r * zz[0].real, cy + r * zz[0].imag),
          (cx + r * zz[1].real, cy + r * zz[1].imag), col=col, ms=9, lw=1.5)
ax.plot([cx + r, cx - r], [cy, cy], "o", color=INK, ms=3, zorder=4)
ax.text(cx + r + 0.08, cy, "$+1$", fontsize=7.5, va="center")
ax.text(cx - r - 0.08, cy, "$-1$", fontsize=7.5, va="center", ha="right")
ax.text(cx, cy - r - 0.12, r"$+e^{-ik/2}$", color=C1, fontsize=8,
        ha="center", va="top")
ax.text(cx, cy + r + 0.1, r"$-e^{-ik/2}$", color=C3, fontsize=8,
        ha="center", va="bottom")
ax.text(cx, cy + r + 0.48, "eigenvalues of $\\Gamma(k)$\nas $k$ runs from $0$ to $2\\pi$",
        fontsize=7.5, ha="center", va="bottom", color=INK2)

# ------------------------------------------------------------------ (c)
ax = fig.add_axes(RECT["c"])
blank(ax, (-0.25, 7.65), (-0.55, 3.75))
ax.set_title("(c) one step $U$: coins and partial shifts only", loc="left",
             pad=2)
ops = [(r"$R_\alpha$", "c"), (r"$S_\uparrow$", "s"), (r"$R_\beta$", "c"),
       (r"$S_\uparrow S_\downarrow$", "s"), (r"$R_{\beta}'$", "c"),
       (r"$S_\downarrow$", "s"), (r"$R_{\alpha}'$", "c")]
xb = np.linspace(0.35, 7.05, len(ops))
yb = 2.95
for (lab, kind), x in zip(ops, xb):
    ax.add_patch(FancyBboxPatch((x - 0.38, yb - 0.27), 0.76, 0.54,
                                boxstyle="round,pad=0.02",
                                fc=NEUTRAL if kind == "c" else "white",
                                ec=INK2 if kind == "c" else C2, lw=0.8))
    ax.text(x, yb, lab, ha="center", va="center", fontsize=8.5)
for x1, x2 in zip(xb[:-1], xb[1:]):
    arrow(ax, (x1 + 0.4, yb), (x2 - 0.4, yb), col=INK2, ms=6, lw=0.7)
ax.text(3.7, yb + 0.5, r"order of operations ($R'$: coin angles of site $x-1$)",
        ha="center", fontsize=7.5, color=INK2)
# light-cone sketch: up moves right, down moves left
x_of = lambda j: 1.65 + 1.1 * j
lev = np.array([0.15, 0.75, 1.45, 2.05])
for j in range(5):
    ax.plot([x_of(j)] * 2, [lev[0] - 0.05, lev[-1] + 0.05], color=RULE, lw=0.6,
            zorder=0)
    ax.text(x_of(j), lev[0] - 0.3, ["$x-2$", "$x-1$", "$x$", "$x+1$", "$x+2$"][j],
            ha="center", va="center", fontsize=7.5, color=INK2)
pu = [(x_of(2), lev[0]), (x_of(3), lev[1]), (x_of(4), lev[2]), (x_of(4), lev[3])]
pd = [(x_of(2), lev[0]), (x_of(2), lev[1]), (x_of(1), lev[2]), (x_of(0), lev[3])]
for path, col, lab, dx in ((pu, C1, r"$\uparrow$", 0.18), (pd, C3, r"$\downarrow$", -0.18)):
    for (a, b), (c, d) in zip(path[:-1], path[1:]):
        if (a, b) != (c, d):
            arrow(ax, (a, b), (c, d), col=col, ms=7, lw=1.3)
    ax.text(path[-1][0] + dx, path[-1][1], lab, color=col, fontsize=9,
            ha="center", va="center")
for y0, y1, lab in ((lev[0], lev[1], r"$S_\uparrow$"),
                    (lev[1], lev[2], r"$S_\uparrow S_\downarrow$"),
                    (lev[2], lev[3], r"$S_\downarrow$")):
    ax.text(0.35, (y0 + y1) / 2, lab, fontsize=8, color=INK2, va="center",
            ha="center")

# ------------------------------------------------------------------ (d)
ax = fig.add_axes(RECT["d"])
ax.set_title("(d) a wall binds a mode in each gap", loc="left", pad=4,
             x=-0.2)
pL = np.radians([153, 99, -134, -61])
pR = np.radians([-160, 35, -71, -116])
NS = 120
i = np.arange(NS) % 2
right = np.arange(NS) >= NS // 2
al = np.where(right, np.where(i == 0, pR[0], pR[1]), np.where(i == 0, pL[0], pL[1]))
be = np.where(right, np.where(i == 0, pR[2], pR[3]), np.where(i == 0, pL[2], pL[3]))
Tm, V = schur(np.asarray(U_profile(al, be), complex), output="complex")
ev = np.diag(Tm)                    # orthonormal eigenvectors (U is unitary)
# each of +1, -1 is doubly degenerate on the ring (one mode per wall): rotate
# within the eigenspace to the state localised at the central wall
near = np.repeat(np.abs(np.arange(NS) - NS // 2) <= NS // 4, 2)
dens = {}
for tag, target in (("0", 1.0), ("pi", -1.0)):
    idx = np.where(np.abs(ev - target) < 1e-6)[0]
    assert len(idx) == 2
    Q = V[:, idx]
    wq, cq = np.linalg.eigh(Q[near].conj().T @ Q[near])
    m = Q @ cq[:, -1]
    assert wq[-1] > 0.999
    dens[tag] = (np.abs(m) ** 2).reshape(NS, 2).sum(1)
x = np.arange(NS) - NS // 2
sel = np.abs(x + 0.5) <= 6
ax.axvspan(-7, -0.5, color=NEUTRAL, lw=0)
ax.bar(x[sel] - 0.2, dens["0"][sel], width=0.4, color=C1,
       label=r"$\varepsilon=0$")
ax.bar(x[sel] + 0.2, dens["pi"][sel], width=0.4, color=C2,
       label=r"$\varepsilon=\pi$")
ax.axvline(-0.5, color=INK2, lw=0.8, ls="--")
ax.set_xlim(-6.5, 6.5)
ax.set_xticks(range(-6, 7, 2))
top = max(dens["0"].max(), dens["pi"].max())
ax.set_ylim(0, 1.45 * top)
ax.text(-3.5, 1.3 * top, r"$(\zeta_0,\zeta_\pi)=(0,0)$", ha="center",
        fontsize=7.5)
ax.text(3.5, 1.3 * top, r"$(\zeta_0,\zeta_\pi)=(1,1)$", ha="center",
        fontsize=7.5)
ax.set_xlabel("site $x$", fontsize=8)
ax.set_ylabel("weight on site", fontsize=8)
ax.legend(loc="center right", bbox_to_anchor=(1.0, 0.62), fontsize=7.5,
          handlelength=1.0)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)

FIGURES.mkdir(exist_ok=True)
fig.savefig(FIGURES / "fig0_schematic.png")
print("wrote", FIGURES / "fig0_schematic.png")
