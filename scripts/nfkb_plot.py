"""Shared plotting helpers for plot_*.py (style, LaTeX labels, legend placement, size options, figure index).

Text is typeset by LaTeX (text.usetex, Computer Modern) when latex, dvipng and gs are installed, otherwise by
matplotlib mathtext in Computer Modern. Labels are written for both: TeX specials (%, _) only inside $...$.
"""
import argparse
import logging
import re
import shutil
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_agg import RendererAgg
from matplotlib.colors import to_rgb
from nfkb_common import write_figure_index

USETEX = all(shutil.which(x) for x in ("latex", "dvipng", "gs"))
UGML = r"$\mu$g mL$^{-1}$"
PER_UGML = r"mL $\mu$g$^{-1}$"
DOSE_LABEL = rf"$\mathit{{A.\ fukudo}}$ ({UGML})"
READOUT_LABEL = {"p65": "p-p65/p65", "ikba": r"p-I$\kappa$B$\alpha$/I$\kappa$B$\alpha$"}
# parameter -> math symbol (without $) and unit; h_j(c) = q_h rho_j c/(K_j + c), s = q_h/K, kappa = 1/K,
# q_p65 = relative strength of the direct p50/p65 term (p65_scale), A_p65 = rho_p65 q_p65 q_h
SYMBOL = {"s": "s", "kappa": r"\kappa", "qh": "q_h", "K": "K", "p65_scale": r"q_{\mathrm{p65}}",
          "kappa_p65": r"\kappa_{\mathrm{p65}}", "K_p65": r"K_{\mathrm{p65}}", "A_p65": r"A_{\mathrm{p65}}", "hill": r"n_{\mathrm{H}}", "h0": r"a\,(100\ \mu\mathrm{g\,mL^{-1}})^{n_{\mathrm{H}}}", "a": r"a"}
UNIT = {"s": PER_UGML, "kappa": PER_UGML, "kappa_p65": PER_UGML, "K": UGML, "K_p65": UGML}
FIT_SUFFIX = {"_p65off": r" + $f$","_ikba_to_ikk": r" (I$\kappa$B$\alpha$ $\to$ IKK)", "_il1r_only": " (IL-1R only)"}
QBEST = r"Q_{\mathrm{best}}"
COLOR = {"p65": "tab:blue", "ikba": "tab:orange"}
LINES = ["-", "--", "-.", ":"]


def sym(p: str) -> str:
    """Math symbol of a fit parameter, without $ (kappa_p65 -> \\kappa_{\\mathrm{p65}})."""
    return SYMBOL.get(p, r"\mathrm{%s}" % p.replace("_", r"\_"))


def param_label(p: str) -> str:
    """Axis label: symbol and unit."""
    return f"${sym(p)}$" + (f" ({UNIT[p]})" if p in UNIT else "")


def fit_label(name: str) -> str:
    """Legend name of a results prefix: fit_P2 -> P2, fit_P2_p65off -> P2 + f (treated-p65 scale factor)."""
    label = name.removeprefix("fit_")
    for suffix, text in FIT_SUFFIX.items(): label = label.replace(suffix, text)
    return label.replace("_", r"$\_$")


def sci(x: float, digits: int = 2) -> str:
    """Scientific notation for math mode, without $ (6.68e-03 -> 6.68\\times10^{-3})."""
    m, e = f"{x:.{digits}e}".split("e")
    return rf"{m}\times10^{{{int(e)}}}"


def tint(color, alpha: float):
    """Opaque colour that looks like `color` at `alpha` over white (EPS has no transparency)."""
    return tuple(1 - alpha * (1 - c) for c in to_rgb(color))


def _visible(s: str) -> int:
    """Approximate number of printed characters of a LaTeX label."""
    s = re.sub(r"\\math(?:rm|it)\{([^}]*)\}", r"\1", s)
    return len(re.sub(r"[$\\{}^_]", "", re.sub(r"\\[A-Za-z]+", "x", s)))


def two_lines(label: str, width: int = 24) -> str:
    """Split a label longer than `width` printed characters at the space outside $...$ that gives the most even
    lines; a break after ':', ';', ',' or before '(' is preferred."""
    if _visible(label) <= width: return label
    best, math = None, False
    for i, ch in enumerate(label):
        if ch == "$": math = not math
        if ch != " " or math: continue
        a, b = label[:i], label[i + 1:]
        score = max(_visible(a), _visible(b)) - 6 * (a.endswith((":", ";", ",")) or b.startswith("("))
        if best is None or score < best[0]: best = (score, f"{a}\n{b}")
    return best[1] if best else label


def _ink(ax, background: bool) -> np.ndarray:
    """Pixels of the axes box (row 0 = top) covered by its data artists: those below zorder 1 (background spans
    such as axvspan) if `background`, else all others. Grid, spines and legend are not drawn."""
    fig = ax.figure
    r = RendererAgg(int(fig.bbox.width), int(fig.bbox.height), fig.dpi)
    for a in sorted((*ax.lines, *ax.collections, *ax.patches, *ax.texts, *ax.images), key=lambda a: a.get_zorder()):
        if a.get_visible() and (a.get_zorder() < 1) == background: a.draw(r)
    alpha = np.asarray(r.buffer_rgba())[..., 3]
    x0, y0, x1, y1 = np.round(ax.bbox.extents).astype(int); n = alpha.shape[0]
    return alpha[n - y1:n - y0, x0:x1] > 0


def _window_sums(m: np.ndarray, h: int, w: int) -> np.ndarray:
    """Sum of m over every h x w window, indexed by the window's top-left pixel."""
    s = np.zeros((m.shape[0] + 1, m.shape[1] + 1)); s[1:, 1:] = m.cumsum(0).cumsum(1)
    return s[h:, w:] - s[:-h, w:] - s[h:, :-w] + s[:-h, :-w]


def _free_spot(ax, leg):
    """(row, col, h, w, H, W) of a legend box inside the axes that keeps half a font size from every data pixel,
    covers the fewest background pixels and lies nearest an axes corner (ties: upper right); None if there is none."""
    fig = ax.figure
    bb = leg.get_window_extent(fig.canvas.get_renderer()); h, w = int(np.ceil(bb.height)), int(np.ceil(bb.width))
    hard, soft = _ink(ax, False), _ink(ax, True); H, W = hard.shape
    pad = int(np.ceil(0.5 * leg.prop.get_size_in_points() * fig.dpi / 72))
    if h + 2 * pad > H or w + 2 * pad > W: return None
    R, C = np.meshgrid(np.arange(pad, H - pad - h + 1), np.arange(pad, W - pad - w + 1), indexing="ij")
    busy = _window_sums(hard, h + 2 * pad, w + 2 * pad)[R - pad, C - pad]
    corner = np.hypot(np.minimum(C - pad, W - pad - w - C), np.minimum(R - pad, H - pad - h - R))
    cost = 1e6 * _window_sums(soft, h, w)[R, C] + corner + 1e-3 * (W - w - C + R)
    cost[busy > 0] = np.inf
    i = np.unravel_index(np.argmin(cost), cost.shape)
    return None if np.isinf(cost[i]) else (R[i], C[i], h, w, H, W)


def place_legend(ax, ncols=(1, 2), width: int = 24, handles=None):
    """Legend in empty space: labels longer than `width` printed characters on two lines, the frame where it keeps
    clear of all data (background spans such as axvspan only if unavoidable), as near an axes corner as possible.
    Without such a place for any column count in `ncols`, the y-range is extended in 10% steps (top first).
    `handles` (labelled proxy artists) replaces the axes' own labelled artists."""
    if handles is None: handles, labels = ax.get_legend_handles_labels()
    else: labels = [h.get_label() for h in handles]
    if not handles: return None
    fig, labels = ax.figure, [two_lines(l, width) for l in labels]
    ylim, t = ax.get_ylim(), ax.yaxis.get_transform()
    lo, hi = t.transform(np.array(ylim)); span = hi - lo
    for k in range(7):
        for bottom, top in ((0, 0),) if k == 0 else ((0, k), (k, 0)):
            ax.set_ylim(t.inverted().transform(np.array([lo - 0.1 * bottom * span, hi + 0.1 * top * span])))
            fig.tight_layout()
            for nc in ncols:
                spot = _free_spot(ax, ax.legend(handles, labels, ncols=nc, loc="upper right"))
                if spot is None: continue
                r, c, h, w, H, W = spot
                vert, y = ("upper", 1 - r / H) if r < H - r - h else ("lower", 1 - (r + h) / H)
                horiz, x = ("right", (c + w) / W) if W - c - w < c else ("left", c / W)
                leg = ax.legend(handles, labels, ncols=nc, loc=f"{vert} {horiz}", bbox_to_anchor=(x, y), borderaxespad=0)
                leg.get_frame().set_linewidth(0.6)
                return leg
    ax.set_ylim(ylim); print("warning: no empty place for the legend, loc='best'")
    leg = ax.legend(handles, labels, ncols=ncols[0]); leg.get_frame().set_linewidth(0.6)
    return leg


def figure_args(desc: str):
    """--width/--height (inch), --font (pt), --dpi, --pdf, --eps, --no-title. Adjust size/font, not dpi, when text looks small."""
    ap = argparse.ArgumentParser(description=desc)
    ap.add_argument("--width", type=float, default=5.5); ap.add_argument("--height", type=float, default=4.0)
    ap.add_argument("--font", type=float, default=9.0); ap.add_argument("--dpi", type=int, default=300)
    ap.add_argument("--pdf", action="store_true", help="also save a PDF")
    ap.add_argument("--eps", action="store_true", help="also save an EPS (LaTeX/Overleaf)")
    ap.add_argument("--title", action=argparse.BooleanOptionalAction, default=True, help="panel title (--no-title for manuscript panels; the caption carries it)")
    return ap


def style(font: float):
    plt.rcParams.update({"font.size": font, "axes.titlesize": font + 1, "axes.labelsize": font, "legend.fontsize": font - 1,
                         "xtick.labelsize": font - 1, "ytick.labelsize": font - 1, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.grid": True, "grid.color": "0.88", "grid.linewidth": 0.5,
                         "legend.frameon": True, "legend.framealpha": 1.0, "legend.fancybox": False, "legend.edgecolor": "0.8",
                         "font.family": "serif", "pdf.fonttype": 42, "ps.fonttype": 42})
    if USETEX: plt.rcParams.update({"text.usetex": True, "font.serif": ["Computer Modern Roman"]})
    else:
        plt.rcParams.update({"mathtext.fontset": "cm", "font.serif": ["cmr10"], "axes.formatter.use_mathtext": True})
        logging.getLogger("fontTools").setLevel(logging.ERROR)   # Type 42 embedding of cmr10 warns about its old font timestamps


def save(fig, path, dpi: int, pdf: bool, eps: bool):
    fig.tight_layout(); fig.savefig(path.with_suffix(".png"), dpi=dpi)
    if pdf: fig.savefig(path.with_suffix(".pdf"))
    if eps: fig.savefig(path.with_suffix(".eps"))
    plt.close(fig); write_figure_index(); print("->", path.with_suffix(".png"))
