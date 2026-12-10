"""Figure 3: simulation at equal long-read budget.
Inputs: results/sim/main/scenarios_by_metric.tsv, results/sim/main/paired_by_metric.tsv."""
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
import figstyle as S

S.setup()
M = S.RES / "sim" / "main"
sc = pd.read_csv(M / "scenarios_by_metric.tsv", sep="\t")
pr = pd.read_csv(M / "paired_by_metric.tsv", sep="\t")
BUD = int(sorted(sc.budget.unique())[1])           # middle budget (108,100 long reads)
BUDS = sorted(sc.budget.unique())
PANELS = sorted(p for p in sc.panel_size.unique() if p > 0)
METRICS = [("equal", "All\ngenes"), ("depth0", "Shallow\nthird"), ("depth1", "Middle\nthird"),
           ("depth2", "Deep\nthird"), ("exprw", "Expr.-\nweighted")]
SHADE = {p: c for p, c in zip(PANELS, ["#d0d0d0", "#808080", "#101010"])}

LW = {p: w for p, w in zip(PANELS, [0.8, 1.3, 2.0])}   # line width also separates panel sizes in greyscale
fig, axs = plt.subplots(2, 2, figsize=(S.W2, 14 * S.CM), gridspec_kw=dict(hspace=0.95, wspace=0.38))

# a: squared usage error against panel size, equal weight
ax = axs[0, 0]
pols = ["uniform", "expr", "K", "K_expr50", "invvar", "voi_first", "voi_capacity"]
base = sc[(sc.policy == "none") & (sc.budget == BUD) & (sc.measure == "sq") & (sc.metric == "equal")].iloc[0]
ax.axhline(base["mean"] * 1000, color=S.POLICY["none"][1], ls=S.POLICY["none"][3], lw=1.0)
ax.text(PANELS[0], base["mean"] * 1000 - 0.5, "No panel", ha="left", va="top", fontsize=7, color=S.POLICY["none"][1])
for p in pols:
    lab, col, mk, ls, _ = S.POLICY[p]
    d = sc[(sc.policy == p) & (sc.budget == BUD) & (sc.measure == "sq") & (sc.metric == "equal") & (sc.panel_size > 0)].sort_values("panel_size")
    ax.errorbar(d.panel_size, d["mean"] * 1000, yerr=[(d["mean"] - d.lo) * 1000, (d.hi - d["mean"]) * 1000],
                color=col, marker=mk, ls=ls, capsize=1.5, elinewidth=0.6, label=lab, lw=1.6 if p.startswith("voi") else 1.0)
ax.set_xscale("log"); ax.set_xticks(PANELS); ax.set_xticklabels([str(p) for p in PANELS])
ax.minorticks_off()
ax.set_xlabel("Genes on the panel"); ax.set_ylabel("Squared usage error ($\\times10^{3}$)"); ax.set_ylim(None, 31)
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.3), ncol=2, fontsize=6.3, handlelength=2.2, columnspacing=1.0)
S.panel_letter(ax, "a", dx=-0.2)

def grouped(ax, versus, letter):
    w = 0.26
    for j, p in enumerate(PANELS):
        vals, lo, hi = [], [], []
        for m, _ in METRICS:
            r = pr[(pr.policy == "voi_capacity") & (pr.versus == versus) & (pr.budget == BUD) & (pr.panel_size == p) &
                   (pr.measure == "sq") & (pr.metric == m)].iloc[0]
            vals.append(100 * r.rel_reduction); lo.append(100 * (r.rel_reduction - r.rel_lo)); hi.append(100 * (r.rel_hi - r.rel_reduction))
        xs = np.arange(len(METRICS)) + (j - 1) * w
        ax.bar(xs, vals, w * 0.92, color=SHADE[p], edgecolor="k", linewidth=0.4, label=f"{p} genes",
               yerr=[lo, hi], error_kw=dict(elinewidth=0.6, capsize=1.2))
    ax.axhline(0, color="k", lw=0.6)
    ax.set_xticks(range(len(METRICS))); ax.set_xticklabels([l for _, l in METRICS], fontsize=6.5)
    ax.set_ylabel("Error reduction (%)")

grouped(axs[0, 1], "K_expr50", "b")
axs[0, 1].set_ylim(-15, 115)
axs[0, 1].legend(loc="upper right", fontsize=6.5, handlelength=1.2, title="Against K-value with expression filter", title_fontsize=6.5)
S.panel_letter(axs[0, 1], "b", dx=-0.2)
grouped(axs[1, 0], "none", "c")
axs[1, 0].set_ylim(-25, 115)
axs[1, 0].legend(loc="upper right", fontsize=6.5, handlelength=1.2, title="Against no panel", title_fontsize=6.5)
S.panel_letter(axs[1, 0], "c", dx=-0.2)

# d: equal-weight reduction against budget
ax = axs[1, 1]
for p in PANELS:
    for versus, ls, mk in [("K_expr50", "-", "o"), ("none", (0, (3, 1.5)), "s")]:
        d = pr[(pr.policy == "voi_capacity") & (pr.versus == versus) & (pr.panel_size == p) & (pr.measure == "sq") &
               (pr.metric == "equal")].sort_values("budget")
        ax.errorbar(d.budget, 100 * d.rel_reduction, yerr=[100 * (d.rel_reduction - d.rel_lo), 100 * (d.rel_hi - d.rel_reduction)],
                    color=SHADE[p] if p != PANELS[0] else "#a8a8a8", ls=ls, marker=mk, ms=3.5, capsize=1.2, elinewidth=0.5, lw=LW[p])
ax.axhline(0, color="k", lw=0.6)
ax.set_xscale("log"); ax.set_xticks(BUDS); ax.set_xticklabels([f"{int(b):,}" for b in BUDS], fontsize=6.8); ax.minorticks_off()
ax.set_xlabel("Long reads in total"); ax.set_ylabel("Error reduction (%)")
from matplotlib.lines import Line2D
hs = [Line2D([], [], color=SHADE[p] if p != PANELS[0] else "#a8a8a8", lw=LW[p], label=f"{p} genes") for p in PANELS] + \
     [Line2D([], [], color="k", ls="-", marker="o", ms=3.5, label="vs K-value with filter"),
      Line2D([], [], color="k", ls=(0, (3, 1.5)), marker="s", ms=3.5, label="vs no panel")]
ax.legend(handles=hs, loc="upper center", bbox_to_anchor=(0.5, -0.28), ncol=2, fontsize=6.3, handlelength=2.0)
S.panel_letter(ax, "d", dx=-0.2)
S.save(fig, "fig3_simulation")
