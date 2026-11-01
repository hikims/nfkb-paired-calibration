"""[plot 2] Data vs fitted model curve, one figure per readout (overlay several fits with --fits).
input : results/<prefix>_curve.csv, _residuals.csv (calc_02)     output: figure/<prefix>/dose_response_{p65,ikba}.png
run   : python3 scripts/plot_02_fit_dose_response.py --fit fit_P3
        python3 scripts/plot_02_fit_dose_response.py --fits fit_P1 fit_P2 fit_P3 fit_P4
"""
from nfkb_common import *  # noqa
from nfkb_plot import *  # noqa

ap = figure_args(__doc__); ap.add_argument("--fit", default=None); ap.add_argument("--fits", nargs="+", default=None); ap.add_argument("--out", default=None); ap.add_argument("--baseline", action="store_true", help="overlay results/empirical_curve.csv (calc_09)"); ap.add_argument("--baseline-prefix", default="empirical", help="empirical (hyperbolic Emax) or empirical_hill (shared Hill exponent)")
a = ap.parse_args(); style(a.font)
fits = a.fits or [a.fit]; out = fig_dir(a.out or (fits[0] if len(fits) == 1 else "compare_" + "_".join(fits)))
res0 = pd.read_csv(result_path(fits[0], "residuals.csv"))
for ro in res0.readout.unique():
    fig, ax = plt.subplots(figsize=(a.width, a.height))
    g = res0[res0.readout == ro].sort_values("dose_ug_ml")
    ax.errorbar([0] + g.dose_ug_ml.tolist(), [1] + g.observed_ratio.tolist(), yerr=[0] + (g.observed_ratio * g.measurement_sd_log).tolist(),
                fmt="ko", capsize=3, label="observed (mean, log-SD)")
    for k, name in enumerate(fits):
        c = pd.read_csv(result_path(name, "curve.csv")); s = read_summary(name)
        f_off = s.get("p65_offset_factor")
        if f_off and ro == "p65":   # scale-factor hypothesis: treated p65 ratios carry a factor f; the ratio at dose 0 stays 1 by definition
            cc = c[c.dose_ug_ml > 0]
            ax.plot(cc.dose_ug_ml, cc[f"model_ratio_{ro}"], LINES[k % 4], color=f"C{k}", lw=1.5, label=rf"{fit_label(name)} ($Q = {s['Q']:.1f}$; $f = {f_off:.2f}$)")
            ax.plot([0, cc.dose_ug_ml.iloc[0]], [1, cc[f"model_ratio_{ro}"].iloc[0]], ":", color=f"C{k}", lw=0.8)
        else:
            ax.plot(c.dose_ug_ml, c[f"model_ratio_{ro}"], LINES[k % 4], color=f"C{k}", lw=1.5, label=rf"{fit_label(name)} ($Q = {s['Q']:.1f}$)")
    if a.baseline and (RESULTS / f"{a.baseline_prefix}_curve.csv").exists():
        b = pd.read_csv(RESULTS / f"{a.baseline_prefix}_curve.csv")
        blab = r"empirical $E_{\max}$ (per readout)" if a.baseline_prefix == "empirical" else r"empirical $E_{\max}$ (shared $n_{\mathrm{H}}$)"
        ax.plot(b.dose_ug_ml, b[f"model_ratio_{ro}"], "k:", lw=1.2, label=blab)
    ax.set_xlabel(DOSE_LABEL); ax.set_ylabel(f"{READOUT_LABEL[ro]}: ratio to LPS-only"); place_legend(ax)
    save(fig, out / f"dose_response_{ro}", a.dpi, a.pdf, a.eps)
