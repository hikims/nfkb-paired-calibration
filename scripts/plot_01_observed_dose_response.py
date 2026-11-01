"""[plot 1] Observed dose response (ratio to LPS-only; error bars = log-SD of the working error model).
input : results/observed_ratios.csv (calc_01)       output: figure/observed/observed_dose_response.png
run   : python3 scripts/plot_01_observed_dose_response.py [--width 5.5 --height 4 --font 9 --pdf]
"""
from nfkb_common import *  # noqa
from nfkb_plot import *  # noqa

a = figure_args(__doc__).parse_args(); style(a.font)
obs = pd.read_csv(RESULTS / "observed_ratios.csv")
fig, ax = plt.subplots(figsize=(a.width, a.height))
for ro, g in obs.groupby("readout", sort=False):
    g = g.sort_values("dose_ug_ml")
    ax.errorbar([0] + g.dose_ug_ml.tolist(), [1] + g.ratio_to_lps.tolist(), yerr=[0] + (g.ratio_to_lps * g.sd_log).tolist(),
                marker="o", capsize=3, color=COLOR[ro], label=READOUT_LABEL[ro])
ax.set_xlabel(DOSE_LABEL); ax.set_ylabel("ratio to LPS-only"); ax.set_xticks([0, 50, 100, 200]); place_legend(ax)
save(fig, fig_dir("observed") / "observed_dose_response", a.dpi, a.pdf, a.eps)
