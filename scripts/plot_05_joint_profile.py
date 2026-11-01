"""[plot 5] Joint profile contour (delta Q over a 2-D parameter grid).
input : results/<prefix>_joint_<p1>_<p2>.csv (calc_14)     output: figure/<prefix>/joint_<p1>_<p2>.png
run   : python3 scripts/plot_05_joint_profile.py --fit fit_P2 --params s p65_scale [--threshold 3.84]
"""
from nfkb_common import *  # noqa
from nfkb_plot import *  # noqa
from matplotlib.ticker import LogFormatterSciNotation, LogLocator, NullFormatter

ap = figure_args(__doc__); ap.add_argument("--fit", required=True); ap.add_argument("--params", nargs=2, required=True)
ap.add_argument("--threshold", type=float, default=5.99, help="delta-Q contour to draw (5.99 = chi2 95%%, 2 dof; use the bootstrap-calibrated value if available)")
a = ap.parse_args(); style(a.font)
d = pd.read_csv(result_path(a.fit, f"joint_{a.params[0]}_{a.params[1]}.csv")); s = read_summary(a.fit)
P = d.pivot(index=a.params[1], columns=a.params[0], values="delta_Q")
fig, ax = plt.subplots(figsize=(a.width, a.height))
X, Y = np.meshgrid(P.columns.to_numpy(), P.index.to_numpy())
cs = ax.contourf(X, Y, np.minimum(P.to_numpy(), 30), levels=np.linspace(0, 30, 16), cmap="viridis_r"); fig.colorbar(cs, ax=ax, label=r"$\Delta Q$")
ax.contour(X, Y, P.to_numpy(), levels=[a.threshold], colors="white", linewidths=1.3)
def _theta(p):   # h0 = a * (100 ug/mL)^n_H is the ridge coordinate of calc_14 --ridge-c0 100
    return s["theta"]["a"] * 100.0 ** s["theta"]["hill"] if p == "h0" else s["theta"][p]
ax.plot([_theta(a.params[0])], [_theta(a.params[1])], "r*", ms=9)
for p, setter in zip(a.params, (ax.set_xscale, ax.set_yscale)):
    if p in ("K", "s", "kappa", "K_p65", "kappa_p65", "A_p65", "a", "h0"): setter("log")
for axis, lim in ((ax.xaxis, ax.get_xlim()), (ax.yaxis, ax.get_ylim())):   # a log axis shorter than two decades: label 1 and 3 x 10^k
    if axis.get_scale() == "log" and np.log10(lim[1] / lim[0]) < 2:
        axis.set_major_locator(LogLocator(subs=(1, 3))); axis.set_major_formatter(LogFormatterSciNotation(labelOnlyBase=False, minor_thresholds=(np.inf, np.inf))); axis.set_minor_formatter(NullFormatter())
ax.set_xlabel(param_label(a.params[0])); ax.set_ylabel(param_label(a.params[1]))
if a.title: ax.set_title(rf"{fit_label(a.fit)}: joint profile (white: $\Delta Q = {a.threshold:g}$)", fontsize=a.font)
save(fig, fig_dir(a.fit) / f"joint_{a.params[0]}_{a.params[1]}", a.dpi, a.pdf, a.eps)
