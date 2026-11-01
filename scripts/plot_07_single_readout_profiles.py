"""[plot 7] s profiles of the p65-only, IkBa-only and joint fits on one axis (calc_16 + calc_03 of the joint fit).
input : results/single_p65_profile.csv, single_ikba_profile.csv, <joint>_profile.csv    output: figure/single_readouts/profile_s_by_readout.png
run   : python3 scripts/plot_07_single_readout_profiles.py --joint fit_P2 --threshold 3.9
"""
from nfkb_common import *  # noqa
from nfkb_plot import *  # noqa

ap = figure_args(__doc__); ap.add_argument("--joint", default="fit_P2"); ap.add_argument("--threshold", type=float, default=3.9); ap.add_argument("--param", default="s", help="profiled coordinate: s (hyperbolic fits) or a (Hill fits)"); a = ap.parse_args(); style(a.font)
fig, ax = plt.subplots(figsize=(a.width, a.height))
for name, label, color, ls in (("single_p65", f"{READOUT_LABEL['p65']} only", COLOR["p65"], "-"), ("single_ikba", f"{READOUT_LABEL['ikba']} only", COLOR["ikba"], "-"), (a.joint, f"joint ({fit_label(a.joint)})", "k", "--")):
    prof = pd.read_csv(result_path(name, "profile.csv")); g = prof[prof.parameter == a.param].sort_values("fixed_value"); s = read_summary(name)
    ax.plot(g.fixed_value, g.objective - s["Q"], ls, color=color, marker="o", ms=3, label=f"{label}: ${sym(a.param)} = {sci(s['theta'][a.param])}$" + (rf", $n_\mathrm{{H}} = {s['theta']['hill']:.2f}$" if a.param == "a" and "hill" in s["theta"] else ""))
ax.axhline(a.threshold, color="tab:red", ls=":", lw=1, label=rf"$\Delta Q = {a.threshold:g}$"); ax.set_xscale("log"); ax.set_ylim(-0.5, 25)
ax.set_xlabel(f"$s = q_h/K$ ({UNIT['s']})" if a.param == "s" else r"$a = q_h\kappa^{n_\mathrm{H}}$ ((mL $\mu$g$^{-1}$)$^{n_\mathrm{H}}$)"); ax.set_ylabel(r"$\Delta Q$ (profile)"); place_legend(ax)
save(fig, fig_dir("single_readouts") / f"profile_{a.param}_by_readout", a.dpi, a.pdf, a.eps)
