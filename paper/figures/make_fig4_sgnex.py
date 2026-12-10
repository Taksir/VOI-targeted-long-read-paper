"""Figure 4: SG-NEx real-data check.
Inputs: results/sgnex/headline.tsv, strata_across_tests.tsv, truth_quality.tsv, sequin_check.tsv."""
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
import figstyle as S

S.setup()
R = S.RES / "sgnex"
hl = pd.read_csv(R / "headline.tsv", sep="\t")
st = pd.read_csv(R / "strata_across_tests.tsv", sep="\t")
tq = pd.read_csv(R / "truth_quality.tsv", sep="\t")
sq = pd.read_csv(R / "sequin_check.tsv", sep="\t")
K_, B_ = 500, 5000            # panel size and budget shown in b and c (the headline cell of the result summary)
POL = ["none", "K", "K_expr50", "invvar", "voi_first", "voi_capacity"]
X = 1000
SHORT = {"none": "No\npanel", "K": "K", "K_expr50": "K,\nfilter", "invvar": "Post.\nvar.", "voi_first": "Value,\nfirst", "voi_capacity": "Value,\ncap."}
SHORT = [SHORT[p] for p in POL]

fig, axs = plt.subplots(2, 2, figsize=(S.W2, 15.5 * S.CM), gridspec_kw=dict(hspace=1.45, wspace=0.5))

# a: equal-weight gain against budget, only cells where every test configuration was fully fed
ax = axs[0, 0]
for p in POL + ["oracle"]:
    lab, col, mk, ls, _ = S.POLICY[p]
    d = hl[(hl.policy == p) & (hl.k == K_) & (hl.fed_tests == hl.tests)].sort_values("B")
    if d.empty: continue
    ax.errorbar(d.B, X * d.gain_sq_all, yerr=[X * (d.gain_sq_all - d.gain_sq_all_lo), X * (d.gain_sq_all_hi - d.gain_sq_all)],
                color=col, marker=mk, ls=ls, capsize=1.2, elinewidth=0.5, label=lab, lw=1.6 if p.startswith("voi") else 1.0)
ax.set_xscale("log"); ax.set_xticks(sorted(hl.B.unique())); ax.set_xticklabels([f"{int(b):,}" for b in sorted(hl.B.unique())], fontsize=6.3, rotation=30, ha="right"); ax.set_xlabel("Long reads in total"); ax.set_ylabel("Gain in squared usage error ($\\times10^{3}$)")
ax.minorticks_off()
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.55), ncol=2, fontsize=6.3, handlelength=2.2, columnspacing=1.0)
S.panel_letter(ax, "a", dx=-0.34)

# b: gain by short-read depth third
ax = axs[0, 1]
groups = [("short reads: lowest third", "Shallow\nthird"), ("short reads: middle third", "Middle\nthird"),
          ("short reads: highest third", "Deep\nthird")]
w = 0.13
for j, p in enumerate(POL):
    lab, col, mk, ls, h = S.POLICY[p]
    v = []
    for g, _ in groups:
        r = st[(st.policy == p) & (st.k == (0 if p == "none" else K_)) & (st.B == B_) & (st.group == g)].iloc[0]  # "none" is stored with k = 0
        v.append(X * r.gain_sq)
    ax.bar(np.arange(3) + (j - 2.5) * w, v, w * 0.92, color=col, edgecolor="k", linewidth=0.4, hatch=h, label=lab)
ax.set_xticks(range(3)); ax.set_xticklabels([l for _, l in groups])
ax.set_ylabel("Gain in squared usage error ($\\times10^{3}$)")
S.panel_letter(ax, "b", dx=-0.34)

# c: expression-weighted gain
ax = axs[1, 0]
for j, p in enumerate(POL):
    lab, col, mk, ls, h = S.POLICY[p]
    r = hl[(hl.policy == p) & (hl.k == K_) & (hl.B == B_)].iloc[0]
    ax.bar(j, X * r.gain_sq_wexpr, 0.7, color=col, edgecolor="k", linewidth=0.4, hatch=h,
           yerr=[[X * (r.gain_sq_wexpr - r.gain_sq_wexpr_lo)], [X * (r.gain_sq_wexpr_hi - r.gain_sq_wexpr)]],
           error_kw=dict(elinewidth=0.6, capsize=1.5))
ax.set_xticks(range(len(POL))); ax.set_xticklabels(SHORT, fontsize=6.2)
ax.set_ylabel("Expression-weighted gain ($\\times10^{3}$)")
S.panel_letter(ax, "c", dx=-0.34)

# d: error floor of the truth
ax = axs[1, 1]
cats = []
for comp, lab in [("short_vs_known", "Short reads"), ("pooled_long_truth_vs_known", "Long-read truth"), ("test_all_reads_vs_known", "Test long reads")]:
    cats.append((lab, "sequins", sq[sq.comparison == comp].mean_sq.values, "#0072B2", "o"))
for stratum, lab in [("short reads: lowest third", "Shallow"), ("short reads: middle third", "Middle"), ("short reads: highest third", "Deep")]:
    cats.append((lab, "halves", tq[(tq.comparison == "truth_half_vs_half") & (tq.stratum == stratum)].mean_sq.values, "#555555", "s"))
for i, (lab, kind, vals, col, mk) in enumerate(cats):
    xs = i + np.linspace(-0.12, 0.12, len(vals))
    ax.scatter(xs, X * vals, color=col, marker=mk, s=10, zorder=3, edgecolors="k", linewidths=0.3)
    ax.hlines(X * vals.mean(), i - 0.3, i + 0.3, color="k", lw=1.0)
ax.set_xticks(range(len(cats))); ax.set_xticklabels([c[0] for c in cats], fontsize=6.3, rotation=30, ha="right")
ax.axvline(2.5, color="#999999", lw=0.5)
ax.text(1.0, 0.97, "Sequins against\nknown mix", transform=ax.get_xaxis_transform(), fontsize=6.3, ha="center", va="top")
ax.text(4.0, 0.97, "Truth halves by\ndepth third", transform=ax.get_xaxis_transform(), fontsize=6.3, ha="center", va="top")
ax.set_ylim(0, 115)
ax.set_ylabel("Squared usage error ($\\times10^{3}$)")
S.panel_letter(ax, "d", dx=-0.34)

hs = [plt.Rectangle((0, 0), 1, 1, fc=S.POLICY[p][1], ec="k", lw=0.4, hatch=S.POLICY[p][4]) for p in POL]
axs[0, 1].legend(hs, [S.POLICY[p][0] for p in POL], loc="upper center", bbox_to_anchor=(0.5, -0.3), ncol=2, fontsize=6.3, handlelength=1.4)
S.save(fig, "fig4_sgnex")
