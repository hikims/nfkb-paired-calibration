"""[plot 4] Profile curves, one figure per parameter.
input : results/<prefix>_profile.csv (calc_03)      output: figure/<prefix>/profile_<parameter>.png
run   : python3 scripts/plot_04_profiles.py --fit fit_P1
"""
from nfkb_common import *  # noqa
from nfkb_plot import *  # noqa

ap = figure_args(__doc__); ap.add_argument("--fit", required=True); ap.add_argument("--threshold", default=None, help="Q_best + threshold line: one number for all parameters or per-parameter, e.g. s=3.9,kappa=3.0,p65_scale=5.5")
ap.add_argument("--profile", default="profile.csv", help="profile table to plot, e.g. profile_fine.csv for the refined grid (calc_03 --refine); the curve is drawn as Q_best + delta_objective, so a profile computed at another path count stays on the scale of the stored fit")
ap.add_argument("--ymax", type=float, default=None, help="cap the Q axis at Q_best + ymax (profile values above are clipped) so the cut-off crossings stay readable")
a = ap.parse_args(); style(a.font)
def threshold_for(p):
    if not a.threshold: return None
    if "=" not in a.threshold: return float(a.threshold)
    d = dict(kv.split("=") for kv in a.threshold.split(",")); return float(d[p]) if p in d else None
prof = pd.read_csv(result_path(a.fit, a.profile)); s = read_summary(a.fit); out = fig_dir(a.fit)
if "delta_objective" in prof.columns: prof["objective"] = s["Q"] + prof.delta_objective   # the refined profiles use their own optimum at their path count
for p, g in prof.groupby("parameter"):
    fig, ax = plt.subplots(figsize=(a.width, a.height))
    g = g.sort_values("fixed_value")
    ax.plot(g.fixed_value, g.objective, "k-o", ms=3); ax.axhline(s["Q"], color="tab:blue", ls=":", lw=1, label=f"${QBEST} = {s['Q']:.2f}$"); ax.axvline(s["theta"][p], color="tab:blue", ls=":", lw=1)
    if p in ("K", "s", "kappa", "K_p65", "kappa_p65", "A_p65", "a"): ax.set_xscale("log")
    th = threshold_for(p)
    if th: ax.axhline(s["Q"] + th, color="tab:red", ls="--", lw=1, label=rf"${QBEST} + {th:g}$ (calibrated $95\%$)")
    if a.ymax: ax.set_ylim(min(s["Q"], g.objective.min()) - 0.05 * a.ymax, s["Q"] + a.ymax)
    ax.set_xlabel(param_label(p)); ax.set_ylabel("$Q$ (fixed GLS)")
    if a.title: ax.set_title(f"profile of ${sym(p)}$ (flat = not determined by the data)", fontsize=a.font)
    if a.ymax: ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2, frameon=False, fontsize=a.font - 1, handlelength=1.6, columnspacing=1.2)   # above the axes: the capped curve leaves no free corner
    else: place_legend(ax)
    save(fig, out / f"profile_{p}", a.dpi, a.pdf, a.eps)
