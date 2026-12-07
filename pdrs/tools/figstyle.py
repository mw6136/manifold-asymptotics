"""Matplotlib style matching the pgfplots figures of main.tex.

* text typeset by LaTeX (pdflatex, Computer Modern, amsmath, stmaryrd) through the PGF backend, at the
  sizes of the 11pt article: labels and tick labels 10 pt, legends 9 pt, panel titles 10 pt;
* figure widths in inches of the paper's \\textwidth (6.5 in: 11pt article, 1 in margins);
* an axis box with inward ticks on all four sides (major 0.15 cm, minor 0.1 cm, 0.4 pt) and a
  light grid, as pgfplots grid=both, grid style={gray!20}; minor grid lines on log axes only;
* data lines 0.8 pt (pgfplots "thick"), marks of 2 pt radius;
* the xcolor colors that main.tex uses (black, red, blue, teal, orange!90!black, violet,
  cyan!70!black); all text, guide lines (slopes) and reference lines (Zst, zero, chi_E, lambda_m, lambda_u)
  in black, the grid in gray!20;
* legends framed in black on white, cells left aligned (legend cell align=left), with
  equations and symbols rather than descriptions where a curve is defined by one;
* axis labels written "Name $symbol$ [unit]", with units upright in brackets ([1/s], [K],
  [W/m^3], [$-$] for dimensionless) and descriptive sub/superscripts upright
  (\\mathrm{st}, \\mathrm{ref}, \\max); chi_E, the extinction value of chi_ZZ^st of the
  one-dimensional manifold, carries an italic E as Da_E in main.tex;
* panels titled "(a) ...", "(b) ..." as in the paper's two-panel figure.
* signs as in main.tex's figures: a minus sign in front of a number shortened, a plus sign in front of a
  number slightly smaller (PREAMBLE).

Each figure is written as PDF (vector; filled contours rasterized at 600 dpi) and as a
1200 dpi PNG.
"""
import matplotlib
matplotlib.use("pgf")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

TEXTWIDTH = 6.5          # in

# xcolor names used in main.tex
BLACK = "#000000"
RED = "#ff0000"
BLUE = "#0000ff"
TEAL = "#008080"
ORANGE = "#e67300"       # orange!90!black
VIOLET = "#800080"
CYAN = "#00b3b3"         # cyan!70!black
GRAY = "#737373"         # black!55
C = [BLUE, RED, BLACK, TEAL, ORANGE, VIOLET, CYAN]   # fixed order for categorical series
INK, INK2 = BLACK, GRAY
GRID = "#e6e6e6"         # gray!20
# sequential map for magnitudes (heat release): white -> xcolor blue -> blue!50!black
SEQ = LinearSegmentedColormap.from_list("white_blue", ["#ffffff", "#ccd4ff", "#8093ff", "#3352ff", "#0000ff", "#000080"])
# ordered parameter sweeps (chi_LL, R): blue!35 ... blue!50!black
SWEEP = LinearSegmentedColormap.from_list("sweep", ["#a6a6ff", "#0000ff", "#000059"])

# ----------------------------------------------------------------------------- notation
U_S = r"[$\mathrm{1/s}$]"
U_K = r"[$\mathrm{K}$]"
U_1 = r"[$-$]"
U_Q = r"[$\mathrm{W/m^3}$]"
ZST = r"Z_{\mathrm{st}}"
CHIZZ = r"\chi_{ZZ}"
CHILL = r"\chi_{\Lambda\Lambda}"
CHIZL = r"\chi_{Z\Lambda}"
CHIZZ_ST = r"\chi_{ZZ}^{\mathrm{st}}"
CHILL_REF = r"\chi_{\Lambda\Lambda}^{\mathrm{ref}}"
CHIE = r"\chi_E"         # extinction (turning-point) chi_ZZ^st of the one-dimensional manifold (Da_E in main.tex)
MDOT = r"\dot{m}_\Lambda/\rho"
LM, LU = r"\Lambda_{\mathrm{m}}", r"\Lambda_{\mathrm{u}}"      # lower (middle-branch) and upper edges
LAM_M, LAM_U = r"\lambda_{\mathrm{m}}", r"\lambda_{\mathrm{u}}"  # progress-variable values of the steady 1-D manifold solutions (middle, upper)
YREF = r"Y_{\mathrm{ref}}"

# legend entries of the alignment figures: the edges of the computed solution, the layer inclination
# of main.tex (Eq. tilt), and the edges that the direct cross-diffusion term of the pinned reference
# gives when added to the source term of the a = 0 solution
EDGE_ZL = r"$\dot{m}_\Lambda=0$ (\texttt{maniZL})"
TILT = r"$\left.\mathrm{d}\Lambda/\mathrm{d}Z\right|_{\mathrm{layer}}=" + CHIZL + "/" + CHIZZ + "$"
ZST_LINE = r"$Z=" + ZST + "$"          # the dotted vertical line of the field and edge figures
DIRECT = (r"$(" + MDOT + r")_{a=0}+" + CHIZL + r"\,(\partial^2" + YREF + r"/\partial Z\,\partial\Lambda)/(\partial "
          + YREF + r"/\partial\Lambda)=0$")

LABEL = dict(
    Z=r"Mixture fraction $Z$ [$-$]",
    L=r"Progress variable $\Lambda$ [$-$]",
    chizz=r"Dissipation rate $" + CHIZZ_ST + r"$ " + U_S,
    chizz_e=r"Dissipation rate $" + CHIZZ_ST + "/" + CHIE + r"$ " + U_1,
    chill=r"Dissipation rate $" + CHILL_REF + r"$ " + U_S,
    R=r"Dissipation ratio $\mathcal{R}=" + CHILL_REF + "/" + CHIZZ_ST + r"$ " + U_1,
    Tmax=r"Maximum temperature $T_{\max}$ " + U_K,
    mdot=r"Source term $" + MDOT + r"$ " + U_S,
)
QLAB = (r"Normalized heat release rate $\dot{\omega}/\dot{\omega}_{\max}$ " + U_1 + "\n"
        r"$\textstyle\dot{\omega}=-\sum\nolimits_k h_k\,\dot{m}_k$ " + U_Q
        + r", $\textstyle\dot{\omega}_{\max}=\max\nolimits_{Z,\Lambda}(\dot{\omega})$")
QLAB_SHORT = r"$\dot{\omega}/\dot{\omega}_{\max}$ " + U_1 + r", $\dot{\omega}=-\sum\nolimits_k h_k\,\dot{m}_k$ " + U_Q


def value(sym, v, unit=None, fmt="%g"):
    """'$sym = v$ [unit]' as written in main.tex (e.g. E_a/R = 10^4 [K])."""
    s = r"$%s=%s$" % (sym, fmt % v)
    return s + (r" [$\mathrm{%s}$]" % unit if unit else "")


# LaTeX preamble of each figure.  As in main.tex, a minus sign in front of a number (tick labels, exponents,
# values) is shortened to the width of a digit (0.65 of its length), keeping its thickness, and a plus sign in front of a number is
# scaled to 0.8 about the math axis; the unit [$-$] keeps the full minus.  (Tick labels reach LaTeX as
# \ensuremath{-} followed by the digits, which in math mode is the same minus sign.  The switch waits for
# \begin{document}, after amsmath has recorded the minus sign for its own use.)
PREAMBLE = r"""\usepackage{amsmath}\usepackage{amssymb}\usepackage{stmaryrd}\usepackage[T1]{fontenc}\usepackage{graphicx}
\makeatletter
\mathchardef\figsigns@fullminus=\mathcode`\-
\mathchardef\figsigns@fullplus=\mathcode`\+
\newif\iffigsigns@num
\def\figsigns@stop{\figsigns@stop}
\def\figsigns@digits{0123456789.}
\def\figsigns@loop#1{\ifx#1\figsigns@stop\else\ifx\figsigns@next#1\figsigns@numtrue\fi\expandafter\figsigns@loop\fi}
\def\figsigns@test{\figsigns@numfalse\expandafter\figsigns@loop\figsigns@digits\figsigns@stop}
\def\figsigns@sm#1#2{\scalebox{0.65}[1]{$\m@th#1\figsigns@fullminus$}}
\def\figsigns@sp#1#2{\vcenter{\hbox{\scalebox{0.8}{$\m@th#1\figsigns@fullplus$}}}}
\def\figsigns@shortminus{\mathbin{\mathpalette\figsigns@sm\relax}}
\def\figsigns@smallplus{\mathbin{\mathpalette\figsigns@sp\relax}}
\def\figsigns@minus{\futurelet\figsigns@next\figsigns@minus@}
\def\figsigns@minus@{\figsigns@test\iffigsigns@num\expandafter\figsigns@shortminus\else\expandafter\figsigns@fullminus\fi}
\def\figsigns@plus{\futurelet\figsigns@next\figsigns@plus@}
\def\figsigns@plus@{\figsigns@test\iffigsigns@num\expandafter\figsigns@smallplus\else\expandafter\figsigns@fullplus\fi}
\begingroup\lccode`\~=`\-\lowercase{\endgroup\let~}\figsigns@minus
\begingroup\lccode`\~=`\+\lowercase{\endgroup\let~}\figsigns@plus
\makeatother
\AtBeginDocument{\mathcode`\-="8000 \mathcode`\+="8000\relax}"""


plt.rcParams.update({
    "pgf.texsystem": "pdflatex",
    "pgf.rcfonts": False,
    "pgf.preamble": PREAMBLE,
    "text.usetex": True,
    "font.family": "serif",
    "font.size": 10,
    "axes.labelsize": 10,
    "axes.titlesize": 10,
    "xtick.labelsize": 10,
    "ytick.labelsize": 10,
    "legend.fontsize": 9,
    "legend.title_fontsize": 9,
    "figure.titlesize": 10,
    "axes.linewidth": 0.4,
    "axes.edgecolor": BLACK,
    "axes.labelcolor": BLACK,
    "axes.titlepad": 4.0,
    "axes.labelpad": 3.0,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.top": True,
    "ytick.right": True,
    "xtick.major.size": 4.25,
    "ytick.major.size": 4.25,
    "xtick.minor.size": 2.83,
    "ytick.minor.size": 2.83,
    "xtick.major.width": 0.4,
    "ytick.major.width": 0.4,
    "xtick.minor.width": 0.4,
    "ytick.minor.width": 0.4,
    "xtick.major.pad": 4.0,
    "ytick.major.pad": 4.0,
    "xtick.color": BLACK,
    "ytick.color": BLACK,
    "axes.grid": True,
    "axes.grid.which": "both",
    "axes.axisbelow": True,
    "grid.color": GRID,
    "grid.linewidth": 0.4,
    "grid.linestyle": "-",
    "legend.frameon": True,
    "legend.edgecolor": BLACK,
    "legend.fancybox": False,
    "legend.framealpha": 1.0,
    "legend.borderpad": 0.4,
    "legend.borderaxespad": 0.6,
    "legend.handlelength": 1.9,
    "legend.handletextpad": 0.5,
    "legend.labelspacing": 0.3,
    "legend.columnspacing": 1.0,
    "patch.linewidth": 0.4,
    "lines.linewidth": 0.8,          # pgfplots "thick"
    "lines.markersize": 4.0,         # pgfplots mark size 2pt (radius)
    "lines.markeredgewidth": 0.0,
    "contour.linewidth": 0.8,
    "image.cmap": "viridis",
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.02,
    "figure.dpi": 100,
    "figure.constrained_layout.w_pad": 0.04,
    "figure.constrained_layout.h_pad": 0.04,
    "figure.constrained_layout.wspace": 0.02,
    "figure.constrained_layout.hspace": 0.02,
})


# The figures are drawn for the papers (tools/make_figures.py and tools/paper_copies.py set FIG_PAPER=1): no panel
# letters (the captions name the panels by position or by their titles) and the papers' notation where it differs
# from the previous notes.  FIG_NO_LETTERS=1 drops only the letters.
import os as _os
PAPER = _os.environ.get("FIG_PAPER", "") == "1"
NO_LETTERS = PAPER or _os.environ.get("FIG_NO_LETTERS", "") == "1"


def panel_title(ax, letter, text="", **kw):
    """'(a) text' above the panel, or 'text' alone with FIG_NO_LETTERS=1 (kw: set_title options, such as pad)."""
    ax.set_title(text.strip() if NO_LETTERS else (r"(%s) %s" % (letter, text)).strip(), **kw)


def letters(axs, texts):
    """Title a sequence of panels (a), (b), ... in reading order."""
    for k, (ax, t) in enumerate(zip(axs, texts)):
        panel_title(ax, "abcdefghijklmnop"[k], t)


def bottom_legend(fig, gap=6.0, **kw):
    """Figure legend centered below the panels, its frame about `gap` points below the lowest axis labels.

    Constrained layout reserves room for the legend below the axes and places it borderaxespad above
    the figure's lower edge.  Measured on these figures (matplotlib 3.11, PGF), the gap is
    2 h_pad + 5.3 pt - 2 borderaxespad * fontsize; the pad is kept above 0.1 so that the frame is not
    cut by the lower edge of the figure."""
    h_pad = fig.get_layout_engine().get()["h_pad"] * 72.0                # points
    fs = plt.rcParams["legend.fontsize"]
    kw.setdefault("borderaxespad", max(0.1, (2.0 * h_pad + 5.3 - gap) / (2.0 * fs)))
    return fig.legend(loc="outside lower center", **kw)


def save(fig, path_stem, dpi=1200):
    fig.savefig(str(path_stem) + ".pdf", dpi=600)
    fig.savefig(str(path_stem) + ".png", dpi=dpi)
    plt.close(fig)


# ----------------------------------------------------------------------------- labels along guide lines
import numpy as np
import matplotlib.text as mtext
import matplotlib.transforms as mtransforms
from matplotlib.collections import LineCollection, PathCollection

_NOLINE = (None, "None", "none", "", " ")


def _clip(a, b, x0, y0, x1, y1):
    """the part of the segment a-b inside the box [x0, x1] x [y0, y1] (Liang-Barsky), or None"""
    d, t0, t1 = b - a, 0.0, 1.0
    for p, q in ((-d[0], a[0] - x0), (d[0], x1 - a[0]), (-d[1], a[1] - y0), (d[1], y1 - a[1])):
        if p == 0.0:
            if q < 0.0:
                return None
        elif p < 0.0:
            t0 = max(t0, q / p)
        else:
            t1 = min(t1, q / p)
    return (a + t0 * d, a + t1 * d) if t0 < t1 else None


def _sample(p, q, step):
    n = max(2, int(np.hypot(*(q - p)) / step) + 2)
    t = np.linspace(0.0, 1.0, n)[:, None]
    return p + t * (q - p)


class LineLabel(mtext.Text):
    """Text written along a straight guide line, e.g. "slope 1" on a power law in a log-log panel.

    The angle is that of the line on the page, taken at draw time (after the layout), so the text follows the line;
    the text sits `pad` points to one side of it.  Unless `frac` (position along the visible part of the line, 0-1)
    and `side` (+1 above the line, -1 below) are given, both are chosen at draw time so that the text lies inside the
    axes, alongside its line, and at least `clear` points from everything else drawn in the axes: lines and their
    markers, error bars, other text, an in-axes legend, and the labels added before it.  The axes limits are not
    changed."""

    def __init__(self, line, text, frac=None, side=None, pad=1.5, clear=2.0, prefer=0.5, fontsize=8, **kw):
        kw.setdefault("color", BLACK)
        super().__init__(0.0, 0.0, text, fontsize=fontsize, ha="center", va="bottom", rotation_mode="anchor",
                         transform=mtransforms.IdentityTransform(), clip_on=False, **kw)
        self.set_in_layout(False)
        self._line, self._frac, self._side = line, frac, side
        self._pad, self._clear, self._prefer = pad, clear, prefer
        self._cache = (None, None)

    # the visible part of the guide on the page, left to right, in display units
    def _segment(self):
        xy = self._line.get_transform().transform(np.asarray(self._line.get_xydata(), float))
        xy = xy[np.all(np.isfinite(xy), axis=1)]
        a, b = xy[0], xy[-1]
        if b[0] < a[0]:
            a, b = b, a
        return _clip(a, b, *self.axes.bbox.extents)

    def _obstacles(self, renderer, k):
        """points (with radii) and convex polygons that the text must keep clear of, in display units"""
        ax = self.axes
        pts, rad, polys, soft = [], [], [], []
        step = 0.5 * k
        for ln in ax.lines:
            if ln is self._line or not ln.get_visible() or len(ln.get_xydata()) == 0:
                continue
            d = ln.get_transform().transform(np.asarray(ln.get_xydata(), float))
            ok = np.all(np.isfinite(d), axis=1)
            if ln.get_linestyle() not in _NOLINE and ln.get_linewidth() > 0:
                for i in range(len(d) - 1):
                    if ok[i] and ok[i + 1]:
                        s = _sample(d[i], d[i + 1], step)
                        pts.append(s)
                        rad.append(np.full(len(s), 0.5 * ln.get_linewidth() * k))
            if ln.get_marker() not in _NOLINE and ok.any():
                pts.append(d[ok])
                rad.append(np.full(ok.sum(), (0.5 * ln.get_markersize() + 0.5 * ln.get_markeredgewidth()) * k))
        for c in ax.collections:
            if not c.get_visible():
                continue
            if isinstance(c, LineCollection):
                t = c.get_transform()
                for seg in c.get_segments():
                    seg = t.transform(np.asarray(seg, float))
                    for i in range(len(seg) - 1):
                        s = _sample(seg[i], seg[i + 1], step)
                        pts.append(s)
                        rad.append(np.full(len(s), 0.5 * float(np.max(c.get_linewidths())) * k))
            elif isinstance(c, PathCollection) and len(c.get_offsets()):
                d = c.get_offset_transform().transform(np.asarray(c.get_offsets(), float))
                sz = np.broadcast_to(np.sqrt(c.get_sizes()) * 0.5 * k, (len(d),))
                pts.append(d)
                rad.append(np.asarray(sz, float))
        texts = list(ax.texts)
        for t in texts:
            if t is self or not t.get_visible() or not t.get_text():
                continue
            if isinstance(t, LineLabel):
                if texts.index(t) > texts.index(self):
                    continue                       # labels added later keep clear of this one
                polys.append(t._place(renderer)["poly"])
            else:
                polys.append(np.array(t.get_window_extent(renderer).corners())[[0, 1, 3, 2]])
        leg = ax.get_legend()
        if leg is not None and leg.get_visible():
            polys.append(np.array(leg.get_window_extent(renderer).corners())[[0, 1, 3, 2]])
        for p in ax.patches:                       # shaded bands: allowed, but avoided where possible
            if p.get_visible():
                soft.append(np.array(p.get_window_extent(renderer).corners())[[0, 1, 3, 2]])
        pts = np.concatenate(pts) if pts else np.zeros((0, 2))
        rad = np.concatenate(rad) if rad else np.zeros(0)
        return pts, rad, polys, soft

    def _place(self, renderer):
        ax = self.axes
        key = (id(renderer), float(renderer.dpi), tuple(np.round(ax.bbox.bounds, 3)), tuple(ax.viewLim.bounds))
        if self._cache[0] == key:
            return self._cache[1]
        k = renderer.points_to_pixels(1.0)                     # display units per point
        w, h, _ = renderer.get_text_width_height_descent(self.get_text(), self.get_fontproperties(), ismath="TeX")
        seg = self._segment()
        if seg is None:
            res = dict(anchor=(0.0, 0.0), theta=0.0, va="bottom", poly=np.zeros((4, 2)), ok=False)
            self._cache = (key, res)
            return res
        a, b = seg
        L = np.hypot(*(b - a))
        u = (b - a) / L                                        # along the line, left to right
        n = np.array([-u[1], u[0]])                            # normal, pointing above the line
        theta = np.degrees(np.arctan2(u[1], u[0]))
        pts, rad, polys, soft = self._obstacles(renderer, k)
        x0, y0, x1, y1 = ax.bbox.extents
        margin = 2.0 * k
        fracs = [self._frac] if self._frac is not None else list(np.linspace(0.04, 0.96, 47))
        sides = [self._side] if self._side else [1, -1]
        # where data run along the guide itself (points within their radius + 1 pt of it), the text may stand a
        # little further off the line, above them; nothing else may come between the text and its line
        pads = [self._pad] + ([3.0, 4.5, 6.0] if self._frac is None else [])
        if len(pts):
            rel0 = pts - a
            along0, across0 = rel0 @ u, rel0 @ n
            online = np.abs(across0) <= rad + 1.0 * k
        best = None
        for side in sides:
            for pad in pads:
                lo_y, hi_y = pad * k, pad * k + h              # the text box across the line, on its side
                for f in fracs:
                    s = f * L
                    if self._frac is None and (s - 0.5 * w < 1.0 * k or s + 0.5 * w > L - 1.0 * k):
                        continue                               # the text must run alongside its line
                    anchor = a + s * u + side * pad * k * n
                    corners = np.array([a + s * u + cx * u + side * cy * n for cx, cy in
                                        ((-0.5 * w, lo_y), (0.5 * w, lo_y), (0.5 * w, hi_y), (-0.5 * w, hi_y))])
                    inside = (corners[:, 0].min() >= x0 + margin and corners[:, 0].max() <= x1 - margin and
                              corners[:, 1].min() >= y0 + margin and corners[:, 1].max() <= y1 - margin)
                    c = np.inf
                    if len(pts):
                        lx, ly = along0 - s, side * across0
                        dx = np.maximum(np.abs(lx) - 0.5 * w, 0.0)
                        dy = np.maximum(np.maximum(lo_y - ly, ly - hi_y), 0.0)
                        c = float(np.min(np.hypot(dx, dy) - rad))  # clearance of the text from each point
                        if pad > self._pad:                    # the strip between the line and the text
                            gap = (~online) & (np.abs(lx) <= 0.5 * w + rad) & (ly >= -rad) & (ly <= lo_y + rad)
                            if gap.any():
                                c = min(c, 0.0)
                    ext = np.array([a + s * u + cx * u + side * cy * n for cx, cy in
                                    ((-0.5 * w, 0.0), (0.5 * w, 0.0), (0.5 * w, hi_y), (-0.5 * w, hi_y))])
                    for poly in polys:
                        c = min(c, _poly_clearance(ext, poly))
                    ns = sum(_poly_clearance(corners, p) <= 0.0 for p in soft)
                    cpt = c / k
                    score = (min(cpt, 6.0) - 3.0 * abs(f - self._prefer) - 1.5 * ns - (0.0 if side > 0 else 0.2)
                             - 0.5 * (pad - self._pad))
                    feasible = inside and cpt >= self._clear
                    cand = (feasible, score if feasible else (cpt if inside else -1e9), f, side, anchor, corners)
                    if best is None or cand[:2] > best[:2]:
                        best = cand
        if best is None:
            res = dict(anchor=tuple(a + 0.5 * (b - a) + self._pad * k * n), theta=theta, va="bottom",
                       poly=np.zeros((4, 2)), ok=False)
        else:
            feasible, _, f, side, anchor, corners = best
            if not feasible:
                print("LineLabel: no clear place for %r in %s" % (self.get_text(), ax.get_title()))
            res = dict(anchor=tuple(anchor), theta=theta, va="bottom" if side > 0 else "top", poly=corners,
                       ok=feasible, frac=f, side=side)
        self._cache = (key, res)
        return res

    def _apply(self, renderer):
        p = self._place(renderer)
        self.set_position(p["anchor"])
        self.set_rotation(p["theta"])
        self.set_verticalalignment(p["va"])

    def draw(self, renderer):
        if self.axes is not None and self.get_visible():
            self._apply(renderer)
        super().draw(renderer)

    def get_window_extent(self, renderer=None, dpi=None):
        if renderer is None:
            renderer = self.figure._get_renderer()
        self._apply(renderer)
        return super().get_window_extent(renderer, dpi)


def _poly_clearance(box, poly):
    """separation of two convex quadrilaterals (display units): positive when apart (the largest gap along an edge
    normal of either, a lower bound of the distance), zero or negative when they overlap"""
    gap = -np.inf
    for P in (box, poly):
        for i in range(4):
            e = P[(i + 1) % 4] - P[i]
            nrm = np.array([-e[1], e[0]])
            ln = np.hypot(*nrm)
            if ln == 0.0:
                continue
            nrm = nrm / ln
            pa, pb = box @ nrm, poly @ nrm
            gap = max(gap, pb.min() - pa.max(), pa.min() - pb.max())
    return gap


def line_label(ax, line, text, **kw):
    """Write `text` along the straight guide `line` (a Line2D of `ax`); see LineLabel."""
    t = LineLabel(line, text, **kw)
    ax.add_artist(t)
    return t
