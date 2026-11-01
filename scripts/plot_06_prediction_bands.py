"""[plot 6] Mean-response band and new-observation prediction interval of one fit, per readout.
input : results/<prefix>_prediction_intervals.csv (calc_18), _residuals.csv    output: figure/<prefix>/prediction_bands_{p65,ikba}.png
run   : python3 scripts/plot_06_prediction_bands.py --fit fit_P2
"""
from nfkb_common import *  # noqa
from nfkb_plot import *  # noqa

ap = figure_args(__doc__); ap.add_argument("--fit", required=True); a = ap.parse_args(); style(a.font)
pi = pd.read_csv(result_path(a.fit, "prediction_intervals.csv")); res = pd.read_csv(result_path(a.fit, "residuals.csv")); out = fig_dir(a.fit)
for ro, g in pi.groupby("readout", sort=False):
    g = g.sort_values("dose_ug_ml"); fig, ax = plt.subplots(figsize=(a.width, a.height))
    ax.fill_between(g.dose_ug_ml, g.prediction_interval_low, g.prediction_interval_high, color=tint(COLOR[ro], 0.12), label=rf"prediction interval ($n_{{\mathrm{{new}}}} = {int(g.n_new.iloc[0])}$)")
    ax.fill_between(g.dose_ug_ml, g.mean_band_low, g.mean_band_high, color=tint(COLOR[ro], 0.43), label=r"mean-response band (bootstrap $95\%$)")
    ax.plot(g.dose_ug_ml, g.best_fit_ratio, color=COLOR[ro], lw=1.5, label="best fit")
    o = res[res.readout == ro].sort_values("dose_ug_ml")
    ax.errorbar(o.dose_ug_ml, o.observed_ratio, yerr=o.observed_ratio * o.measurement_sd_log, fmt="ko", capsize=3, label="observed")
    ax.axvspan(50, 200, color=tint("grey", 0.08), lw=0, zorder=0); ax.set_xlabel(DOSE_LABEL); ax.set_ylabel(f"{READOUT_LABEL[ro]}: ratio to LPS-only"); place_legend(ax)
    save(fig, out / f"prediction_bands_{ro}", a.dpi, a.pdf, a.eps)
