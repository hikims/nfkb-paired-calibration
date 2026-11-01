"""[plot 3] Standardised residuals (log model − log observed)/SD by dose.
input : results/<prefix>_residuals.csv       output: figure/<prefix>/residuals.png
run   : python3 scripts/plot_03_residuals.py --fit fit_P3     or  --fits fit_P1 fit_P2 fit_P3 fit_P4 [--dodge 0.03]
style : several fits -> colour = fit (as in plot_02), fits offset sideways by --dodge; one fit -> colour = readout.
        p-p65/p65 solid line, filled circles; p-IkBa/IkBa dashed line, open squares.
"""
from nfkb_common import *  # noqa
from nfkb_plot import *  # noqa
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

READOUT_STYLE = {"p65": dict(ls="-", marker="o"), "ikba": dict(ls="--", marker="s", mfc="white", mew=1.2)}
ap = figure_args(__doc__); ap.add_argument("--fit", default=None); ap.add_argument("--fits", nargs="+", default=None); ap.add_argument("--out", default=None)
ap.add_argument("--dodge", type=float, default=0.03, help="sideways offset between fits as a fraction of the dose range (0 = none)")
a = ap.parse_args(); style(a.font)
fits = a.fits or [a.fit]; out = fig_dir(a.out or (fits[0] if len(fits) == 1 else "compare_" + "_".join(fits)))
fig, ax = plt.subplots(figsize=(a.width, a.height))
for k, name in enumerate(fits):
    res = pd.read_csv(result_path(name, "residuals.csv"))
    dx = (k - (len(fits) - 1) / 2) * a.dodge * (res.dose_ug_ml.max() - res.dose_ug_ml.min())
    for ro, g in res.groupby("readout", sort=False):
        ax.plot(g.dose_ug_ml + dx, g.standardized_residual, color=f"C{k}" if len(fits) > 1 else COLOR[ro], label=READOUT_LABEL[ro], **READOUT_STYLE[ro])
ax.axhline(0, color="k", lw=.8); ax.axhline(2, color="grey", ls=":"); ax.axhline(-2, color="grey", ls=":")
ax.set_xlabel(DOSE_LABEL); ax.set_ylabel(r"$(\log\,\mathrm{model} - \log\,\mathrm{observed})/\mathrm{SD}$")
# several fits: two-factor legend (colour swatch per fit, black line/marker per readout)
handles = None if len(fits) == 1 else ([Patch(color=f"C{k}", label=fit_label(n)) for k, n in enumerate(fits)]
                                       + [Line2D([], [], color="k", label=READOUT_LABEL[ro], **st) for ro, st in READOUT_STYLE.items()])
place_legend(ax, ncols=(1,) if len(fits) == 1 else (2, 1), handles=handles)
save(fig, out / "residuals", a.dpi, a.pdf, a.eps)
