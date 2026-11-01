"""[plot 8] Experimental data panels in the manuscript style: (a, b) phospho/total ratios relative to the vehicle
control for p65 and IkBa (bar = mean of the three independent experiments, points = individual experiments, paired
t-test versus LPS alone) and (c) MTT viability with and without LPS.  Source: the co-author's data workbook.
input : data/mtt_viability.csv, data/western_blot.csv
output: figure/experiment/western_<readout>.{png,pdf,eps}, figure/experiment/viability.{png,pdf,eps}, results/experimental_tests.csv
run   : python3 scripts/plot_08_experimental_data.py --width 3.2 --height 2.5 --font 8 --pdf --eps
"""
from nfkb_common import *  # noqa
from nfkb_plot import *    # noqa
from scipy import stats


a = figure_args("experimental data panels").parse_args(); style(a.font); out = fig_dir("experiment")
d = load_data(DATA / "western_blot.csv"); rows = []
for ro in ("p65", "ikba"):
    g = d[d.readout == ro]; conds = [("Con", 0.0), ("LPS", 0.0), ("treated", 50.0), ("treated", 100.0), ("treated", 200.0)]
    labels = ["Vehicle", "LPS", "50", "100", "200"]
    vals = [g[(g.condition == c) & np.isclose(g.dose_ug_ml, dd)].sort_values("column_id").value.to_numpy() for c, dd in conds]
    lps = vals[1]
    fig, ax = plt.subplots(figsize=(a.width, a.height)); x = np.arange(len(conds))
    ax.bar(x, [v.mean() for v in vals], color=[tint("0.5", 0.35)] * 2 + [tint("C0", 0.45)] * 3, edgecolor="black", lw=0.6, width=0.65)
    rng = np.random.default_rng(1)
    for i, v in enumerate(vals):
        ax.plot(x[i] + rng.uniform(-0.12, 0.12, len(v)), v, "o", color="black", ms=3, zorder=3)
    ymax = max(v.max() for v in vals)
    for i in (2, 3, 4):
        t, p = stats.ttest_rel(vals[i], lps); star = "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else "n.s."
        ax.text(x[i], vals[i].max() + 0.03 * ymax, star, ha="center", va="bottom", fontsize=a.font)
        rows.append({"readout": ro, "dose_ug_ml": conds[i][1], "mean_fold": vals[i].mean(), "sd_fold": vals[i].std(ddof=1), "lps_mean_fold": lps.mean(),
                     "paired_t": t, "p_paired": p, "p_welch": stats.ttest_ind(vals[i], lps, equal_var=False).pvalue, "n": len(vals[i])})
    ax.set_xticks(x); ax.set_xticklabels(labels); ax.set_ylim(0, ymax * 1.18)
    ax.set_ylabel(f"{READOUT_LABEL[ro]} (fold of vehicle)"); ax.set_xlabel(rf"LPS 1 {UGML} + $\mathit{{A.\ fukudo}}$ ({UGML})")
    ax.set_xlim(-0.6, len(conds) - 0.4); ax.grid(axis="x", visible=False)
    save(fig, out / f"western_{ro}", a.dpi, a.pdf, a.eps)
pd.DataFrame(rows).to_csv(RESULTS / "experimental_tests.csv", index=False); print(pd.DataFrame(rows).round(4).to_string(index=False))

# MTT viability (percent of the vehicle control without LPS), from data/mtt_viability.csv
mtt = pd.read_csv(DATA / "mtt_viability.csv")
blocks = {}
for key, lps in (("Without LPS", 0), ("With LPS", 1)):
    sub = mtt[mtt["lps"] == lps]
    blocks[key] = [(float(d), g["viability_percent"].astype(float).tolist()) for d, g in sub.groupby("dose_ug_ml", sort=True)]
no_lps, with_lps = blocks["Without LPS"], blocks["With LPS"]
assert len(no_lps) == 10 and len(with_lps) == 10, (len(no_lps), len(with_lps))
fig, ax = plt.subplots(figsize=(a.width * 1.6, a.height)); x = np.arange(len(no_lps)); w = 0.38
for k, (series, col, lab) in enumerate([(no_lps, "0.75", "without LPS"), (with_lps, "C0", rf"LPS 1 {UGML}")]):
    means = [np.mean(v) for _, v in series]; sds = [np.std(v, ddof=1) for _, v in series]
    ax.bar(x + (k - 0.5) * w, means, width=w, color=tint(col, 0.5), edgecolor="black", lw=0.6, yerr=sds, capsize=2, error_kw={"lw": 0.7}, label=lab)
ax.axhline(100, color="black", lw=0.6, ls=":")
ax.set_xticks(x); ax.set_xticklabels(["0"] + [f"{d:.3g}" if d < 100 else f"{d:g}" for d, _ in no_lps[1:]], rotation=0)
ax.set_xlabel(rf"$\mathit{{A.\ fukudo}}$ ({UGML}), 24 h"); ax.set_ylabel(r"Viability (\% of vehicle, no LPS)"); ax.set_ylim(0, 125); ax.grid(axis="x", visible=False)
place_legend(ax); save(fig, out / "viability", a.dpi, a.pdf, a.eps); write_figure_index()
