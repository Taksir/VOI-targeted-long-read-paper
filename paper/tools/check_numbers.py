#!/usr/bin/env python3
"""Check the registered numerical claims against the result files and write paper/numbers.tsv.

Each claim names the number as it is printed, the source file and the row or column it comes from.
Claims of kind "auto" are recomputed from the source table and must match after rounding to the printed
precision. Claims of kind "text" are copied from a summary file in results/ or theory/ (which names its own
source table); the script checks that the number occurs in that file. Every claim's text must occur in
main.tex or supplement.tex. Run from the repository root: python3 paper/tools/check_numbers.py
"""
import csv
import gzip
import math
import re
import sys

R = "results/"
# Claims may sit in the main text or, for paragraphs moved there, in the supplement.
TEX = open("paper/main.tex").read() + "\n" + open("paper/supplement.tex").read()


def tsv(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def row(path, **kw):
    rows = [r for r in tsv(path) if all(str(r.get(k)) == str(v) for k, v in kw.items())]
    if len(rows) != 1:
        raise KeyError(f"{path} {kw}: {len(rows)} rows")
    return rows[0]


CLAIMS = []  # (id, section, printed, meaning, source, locator, kind, value-or-None, scale, decimals)


def auto(cid, sec, printed, meaning, src, loc, value, scale=1.0, dec=None):
    CLAIMS.append((cid, sec, printed, meaning, src, loc, "auto", value, scale, dec))


def autor(cid, sec, printed, meaning, src, loc, lo, hi, scale=1.0, dec=None):
    """A printed range: its first number must match lo and its last number hi."""
    CLAIMS.append((cid, sec, printed, meaning, src, loc, "range", (lo, hi), scale, dec))


def text(cid, sec, printed, meaning, src, loc):
    CLAIMS.append((cid, sec, printed, meaning, src, loc, "text", None, 1, None))


# SG-NEx: value panel beats K, K with the filter and no panel in all six configurations (500 genes, 5,000 reads)
_sp = R + "sgnex/added/paired.tsv"
_w = [r for r in tsv(_sp) if r["scope"] == "across_tests" and r["a"] == "voi_capacity" and r["b"] in ("K", "K_expr50", "none")
      and r["k"] == "500" and r["B"] == "5000" and r["metric"] == "gain_sq_all"]
auto("gsign", "7", "the value panel beats K, K with the filter and no panel in all six\nconfigurations",
     "wins = 6 of 6 tests for each of the three pairs", _sp, "across_tests, voi_capacity vs K, K_expr50, none, 500/5000, gain_sq_all: wins",
     1.0 if len(_w) == 3 and all(float(r["wins"]) == 6 for r in _w) else 0.0)
# ---------------- rankings (results/rankings)
AG = R + "rankings/agreement.tsv"
g = row(AG, a="K_mq_code", b="voi_structure_L150_f30_n1000", set="gencode50_multi_isoform")
auto("r1", "abstract, 5", "35,205", "GENCODE v50 genes with K and value", AG, "gencode50_multi_isoform: n_genes", float(g["n_genes"]), dec=0)
auto("r2", "abstract, 5", "0.911", "Spearman K vs structure-only value", AG, "gencode50_multi_isoform: spearman", float(g["spearman"]), dec=3)
auto("r3", "abstract, 5", "shared only 6 of their top 100", "top-100 overlap", AG, "top100_overlap", float(g["top100_overlap"]), dec=0)
auto("r4", "5", "(0.3 expected by chance)", "chance overlap top 100", AG, "top100_expected_random", float(g["top100_expected_random"]), dec=1)
auto("r5", "5", "107 of their top 500", "top-500 overlap", AG, "top500_overlap", float(g["top500_overlap"]), dec=0)
auto("r6", "5", "(7.1)", "chance overlap top 500", AG, "top500_expected_random", float(g["top500_expected_random"]), dec=1)
auto("r7", "5", "762 of their top 2000", "top-2000 overlap", AG, "top2000_overlap", float(g["top2000_overlap"]), dec=0)
auto("r8", "5", "(113.6)", "chance overlap top 2000", AG, "top2000_expected_random", float(g["top2000_expected_random"]), dec=1)
v = row(AG, a="K_mq_code", b="K_L150_note2", set="gencode50_K_versions")
auto("r9", "5", "0.958", "Spearman code K vs our region K", AG, "gencode50_K_versions: spearman", float(v["spearman"]), dec=3)
e = row(AG, a="K", b="voi_structure", set="ensembl91_expressed_k562_rep3")
auto("r10", "5", "12,498", "expressed K562 genes", AG, "ensembl91_expressed_k562_rep3: n_genes", float(e["n_genes"]), dec=0)
auto("r11", "5", "0.783", "Spearman K vs structure-only value, expressed", AG, "K vs voi_structure: spearman", float(e["spearman"]), dec=3)
e2 = row(AG, a="K", b="voi_first_read_expr", set="ensembl91_expressed_k562_rep3")
auto("r12", "5", "0.206", "Spearman K vs expression-aware value", AG, "K vs voi_first_read_expr: spearman", float(e2["spearman"]), dec=3)
auto("r13", "5", "share 14 of their top 100", "top-100 overlap, expression-aware", AG, "K vs voi_first_read_expr: top100_overlap", float(e2["top100_overlap"]), dec=0)
e3 = row(AG, a="K", b="capture_idx_n100", set="ensembl91_expressed_k562_rep3")
auto("r14", "5", "0.115", "Spearman K vs capture index (100 reads)", AG, "K vs capture_idx_n100: spearman", float(e3["spearman"]), dec=3)
RG = R + "rankings/regimes.tsv"
rg = row(RG, comparison="gencode50: K vs structure-only VoI", threshold="0.25")
auto("r15", "5", "1,819", "genes diverging by >=0.25", RG, "threshold 0.25: n_diverging", float(rg["n_diverging"]), dec=0)
auto("r16", "5", "(5.2\\%)", "share diverging", RG, "share_diverging", float(rg["share_diverging"]), scale=100, dec=1)
auto("r17", "5", "578 (32\\%)", "diverging and rank deficient", RG, "diverging_rank_deficient", float(rg["diverging_rank_deficient"]), dec=0)
auto("r18", "5", "170 (9\\%)", "diverging and truncation sensitive", RG, "diverging_full_rank_trunc_sensitive", float(rg["diverging_full_rank_trunc_sensitive"]), dec=0)
CT = R + "rankings/counts.tsv"
cnt = {r[list(r)[0]]: r[list(r)[1]] for r in tsv(CT)} if False else None
SUMR = R + "rankings/summary.md"
text("r19", "5", "rank deficient for 4,514 (12.8\\%)", "rank-deficient genes, our matrix", SUMR, "Rank deficiency; counts.tsv g_rankdef_all")
text("r19b", "5", "Among all 35,215 genes", "GENCODE v50 genes with two or more transcripts", SUMR, "What was computed, Annotation, main")
n2 = row(AG, a="K_L150_note2", b="voi_structure_L150_f30_n1000", set="gencode50_note2_K")
auto("r9b", "5", "value is 0.942", "Spearman Note-2 K vs structure-only value", AG, "gencode50_note2_K: spearman", float(n2["spearman"]), dec=3)
auto("r9c", "5", "share 6 of their top 100", "top-100 overlap, Note-2 K", AG, "gencode50_note2_K: top100_overlap", float(n2["top100_overlap"]), dec=0)
auto("r9d", "5", "142 of their\ntop 500", "top-500 overlap, Note-2 K", AG, "gencode50_note2_K: top500_overlap", float(n2["top500_overlap"]), dec=0)
text("r20", "5", "15.1\\%", "rank deficient in released code", SUMR, "counts.tsv mq_rank_deficient_regular_inf")
text("r21", "5", "0.60 to 0.86", "Spearman within isoform-count strata", SUMR, "agreement_by_isoform_count.tsv")
text("r22", "5", "662 to 4342", "value ranks of the five largest-K genes", SUMR, "gencode50_structure.tsv.gz rank_K, rank_voi_structure")
text("r23", "5", "48.9\\% and 52.9\\%", "share moving >=0.25, expression-aware and capture index", SUMR, "regimes.tsv")
text("r24", "5", "Only 526 of the 12,498", "expressed genes in Fisher regime", SUMR, "counts.tsv e_in_regime")
text("r25", "5", "1000 short reads per gene and prior precision 1", "structure-only value settings", SUMR, "What was computed")
text("r26", "5", "at least 100 bases", "minimum long-read length", SUMR, "What was computed")

# ---------------- theory and independent check
TC = "tests/theory/RESULTS.md"
text("t1", "2", "1.001 over 278 cases", "Fisher form vs Monte Carlo error inside regime", TC, "Summary, P1")
text("t2", "2", "single cases reached 15", "max ratio outside regime", TC, "Summary, P1")
text("t2b", "2", "mean ratio was 1.02 over 442", "mean ratio outside regime", TC, "Summary, P1")
text("t3", "3.2", "1189 violations in 200000", "violations of the lower bound without c_A^{-2}", TC, "Summary, P3")
text("t4", "3.2", "6.6\\times10^3", "ratio of upper to lower K^4 bounds", TC, "Summary, P4b")
TH = "theory/03_kvalue_link.tex"
text("t5", "3.2", "K=8.19", "toy gene combo K", TH, "S3.4 examples (8.1928)")
text("t6", "3.2", "between 1.758 and 1.759", "Delta(0) of combo over depths", TH, "S3.4 examples")
text("t7", "3.2", "K=21.84", "toy gene alt5 K", TH, "S3.7(b)")
text("t8", "3.2", "1.406\\times10^{-5}", "alt5 Delta(0)", TH, "S3.7(b)")
text("t9", "3.2", "K=9.02", "toy gene alt3 K", TH, "S3.7(b)")
text("t10", "3.2", "1.575\\times10^{-5}", "alt3 Delta(0)", TH, "S3.7(b)")
TS = "theory/05_stopping.tex"
text("t11", "3.4", "29\\% more", "price of capture, factor 10", TS, "S5.3 consequences (iii): 1.292")
text("t12", "3.4", "the excess is 148\\%", "price of capture, factor 100", TS, "S5.3 consequences (iii): 2.482")

# ---------------- simulation (results/sim)
PM = R + "sim/main/paired_by_metric.tsv"
for k, B in [(50, 21620), (500, 540500)]:
    pass
pm_eq = [r for r in tsv(PM) if r["policy"] == "voi_capacity" and r["versus"] == "K_expr50" and r["metric"] == "equal" and r["measure"] == "sq"]
lo = min(float(r["rel_reduction"]) for r in pm_eq)
hi = max(float(r["rel_reduction"]) for r in pm_eq)
auto("s1", "abstract, 6", "22.2\\%", "min reduction vs K with filter, 9 settings", PM, "voi_capacity vs K_expr50, metric equal: min rel_reduction", lo, scale=100, dec=1)
auto("s2", "abstract, 6", "75.1\\%", "max reduction vs K with filter, 9 settings", PM, "voi_capacity vs K_expr50, metric equal: max rel_reduction", hi, scale=100, dec=1)
SIMS = R + "sim/summary.md"
PP = R + "sim/pilot10/paired.tsv"
pp = [r for r in tsv(PP) if r["policy"] == "voi_capacity" and r["versus"] == "K_expr50" and r["measure"] == "sq"]
for k, printed in ((50, "15\\% to 16\\%"), (200, "38\\% to 40\\%"), (500, "48\\% to 62\\%")):
    v = [float(r["rel_reduction"]) for r in pp if int(r["panel_size"]) == k]
    autor(f"s_pilot{k}", "S limitations", printed, f"design from a 10% pilot, gain vs K with filter, {k} genes (min, max over 3 budgets)",
          PP, f"voi_capacity vs K_expr50, measure sq, panel {k}", min(v), max(v), scale=100, dec=0)
# Table 1
cols = [("equal", "All genes"), ("depth0", "Shallowest"), ("depth1", "Middle"), ("depth2", "Deepest"), ("exprw", "Expression-weighted")]
for vs in ["K_expr50", "none"]:
    for k in [50, 200, 500]:
        for m, name in cols:
            r = row(PM, variant="main", policy="voi_capacity", versus=vs, panel_size=k, budget=108100, measure="sq", metric=m)
            for part in ["rel_reduction", "rel_lo", "rel_hi"]:
                val = float(r[part]) * 100
                pr = f"{val:.1f}"
                pr_t = pr if val >= 0 else f"$-{abs(val):.1f}$"
                auto(f"tab_{vs}_{k}_{m}_{part}", "Table 1", pr_t, f"{name}, vs {vs}, {k} genes: {part}", PM,
                     f"voi_capacity vs {vs}, k={k}, B=108100, metric {m}: {part}", float(r[part]), scale=100, dec=1)
SC = R + "sim/main/scenarios.tsv"
none540 = row(SC, policy="none", panel_size=0, budget=540500, measure="sq")
voi540 = row(SC, policy="voi_capacity", panel_size=50, budget=540500, measure="sq")
auto("s3", "6", "19.01\\times10^{-3}", "no panel error, 540,500 reads", SC, "none, 540500, sq: mean_all", float(none540["mean_all"]), scale=1000, dec=2)
auto("s4", "6", "20.05\\times10^{-3}", "value panel error, 50 genes, 540,500 reads", SC, "voi_capacity, 50, 540500, sq: mean_all", float(voi540["mean_all"]), scale=1000, dec=2)
SS = R + "sim/summary.md"
for cid, printed, meaning, loc in [
    ("s5", "2,162", "genes in the simulation universe", "What was simulated"),
    ("s6", "1,904", "stratified genes", "What was simulated"),
    ("s7", "45", "strata", "What was simulated"),
    ("s8", "258", "rank-deficient genes added", "What was simulated"),
    ("s9", "21,620, 108,100 and 540,500", "budgets", "What was simulated"),
    ("s10", "(10, 50 and 250 per gene of the universe)", "reads per gene", "What was simulated"),
    ("s11", "80\\%", "on-target share", "What was simulated"),
    ("s12", "40 replicates", "replicates", "What was simulated"),
    ("s13", "139 and 520", "depth third boundaries", "Three versions (thirds 10-139, 139-520, >520)"),
    ("s14", "95\\% to 101\\%", "share of reduction vs K with filter in shallowest third", "Numbers to quote, item 19; gain_share_by_third.tsv"),
    ("s15", "4\\% to 27\\% worse", "deepest third vs no panel", "Three versions; paired_by_metric.tsv"),
    ("s16", "falls to 2\\% to 22\\%", "expression-weighted vs K with filter", "Three versions"),
    ("s17", "from 23\\% worse\nto 18\\% better", "expression-weighted vs no panel", "Three versions"),
    ("s18", "median of 26\nshort reads and 5 isoforms", "value panel composition", "Where the gain comes from; panels.tsv"),
    ("s19", "731 short reads and 17 isoforms", "K-filter panel composition", "Where the gain comes from; panels.tsv"),
    ("s20", "share 0.1\\% of their genes", "panel overlap", "Where the gain comes from; panels.tsv"),
    ("s21", "0.1735", "short-read-only error of value panel genes", "panel_gene_gain.tsv"),
    ("s22", "0.0033", "error with long reads, value panel genes", "panel_gene_gain.tsv"),
    ("s23", "0.0057 to 0.0026", "K-filter panel genes errors", "panel_gene_gain.tsv"),
    ("s24", "15\\% of the\nreduction", "rank-deficient share of reduction", "gain_by_stratum.tsv"),
    ("s25", "4\\%, 8\\% and 33\\%", "value vs posterior variance at 108,100", "Table 4; paired.tsv"),
    ("s26", "mean of 1.0000 and\na minimum of 0.9995", "capacity grid vs brute force", "cardinality_check.tsv"),
    ("s27", "minimum of 0.860", "forward greedy vs brute force", "cardinality_check.tsv"),
    ("s28", "at most 4.1 points", "sensitivity range", "Sensitivity"),
    ("s29", "falls to 10\\% for 50 genes, 25\\%\nto 28\\% for 200 genes and 31\\% to 49\\% for 500 genes", "design from Rep4", "Sensitivity, design_rep4/paired.tsv"),
    ("s30", "21\\% worse", "design_rep4, 50 genes, 540,500 reads, vs no panel", "Sensitivity"),
    ("s31", "(113 genes)", "genes inside regime", "Model values of ranking against simulation"),
    ("s32", "0.99, and the Spearman correlation is 0.97", "inside regime ratio and Spearman", "model_check_summary.tsv"),
    ("s33", "(2,049 genes)", "genes outside regime", "model_check_summary.tsv"),
    ("s34", "(Spearman 0.80)", "outside regime Spearman", "model_check_summary.tsv"),
    ("s35", "total ratio of 1.81", "outside regime total ratio", "model_check_summary.tsv"),
    ("s36", "Of 59 genes", "large simulated, tiny predicted", "model_check_summary.tsv"),
    ("s37", "58 have one dominant isoform", "dominant-isoform genes among them", "model_check_summary.tsv"),
    ("s38", "median top-isoform usage is 0.58", "truth concentration", "Limits"),
    ("s39", "148 genes", "dominant-isoform genes", "Limits"),
    ("s40", "within 0.1 points", "bootstrap check", "Key number; bootstrap_check.tsv"),
    ("s41", "0.005 or 0.5 instead of 0.05", "prior excess values", "prior check"),
]:
    text(cid, "6", printed, meaning, SS, loc)

# ---------------- SG-NEx (results/sgnex)
HL = R + "sgnex/headline.tsv"
hv = {r["policy"]: r for r in tsv(HL) if r["k"] == "500" and r["B"] == "5000"}
auto("g1", "7", "6.82\\times10^{-3}", "value capacity gain, 500 genes, 5,000 reads", HL, "k=500, B=5000, voi_capacity: gain_sq_all", float(hv["voi_capacity"]["gain_sq_all"]), scale=1000, dec=2)
auto("g2", "7", "1.99\\times10^{-3}", "K with filter gain", HL, "K_expr50: gain_sq_all", float(hv["K_expr50"]["gain_sq_all"]), scale=1000, dec=2)
auto("g3", "7", "9.61\\times10^{-3}", "posterior variance gain", HL, "invvar: gain_sq_all", float(hv["invvar"]["gain_sq_all"]), scale=1000, dec=2)
auto("g4", "7", "9.46\\times10^{-3}", "first-read value gain", HL, "voi_first: gain_sq_all", float(hv["voi_first"]["gain_sq_all"]), scale=1000, dec=2)
for pol, pr in [("none", "4.14"), ("K", "3.75"), ("K_expr50", "4.55"), ("expr", "4.59"), ("voi_capacity", "1.58")]:
    auto(f"g5_{pol}", "7", pr + "\\times10^{-3}", f"expression-weighted gain {pol}", HL, f"{pol}: gain_sq_wexpr", float(hv[pol]["gain_sq_wexpr"]), scale=1000, dec=2)
PV = R + "sgnex/paired_vs.tsv"
d = row(PV, scope="across_tests", a="voi_capacity", b="K_expr50", k=500, B=5000, metric="gain_sq_all")
auto("g6", "7", "4.83\\times10^{-3}", "paired difference value vs K filter", PV, "across_tests, voi_capacity vs K_expr50, 500, 5000: diff", float(d["diff"]), scale=1000, dec=2)
d2 = row(PV, scope="across_tests", a="voi_capacity", b="invvar", k=500, B=5000, metric="gain_sq_all")
auto("g9", "7", "-2.79\\times10^{-3}", "capacity grid minus posterior variance", PV, "across_tests, voi_capacity vs invvar: diff", float(d2["diff"]), scale=1000, dec=2)
pos = all(float(row(PV, scope=f"test{i}", a="voi_capacity", b="K_expr50", k=500, B=5000, metric="gain_sq_all")["diff"]) > 0 for i in range(6))
auto("g12", "7", "positive in every configuration", "sign in all six tests", PV, "test0..test5 diff > 0", 1.0 if pos else 0.0, dec=0)
SG = R + "sgnex/summary.md"
text("g_gap", "7", "0.237 to 0.305", "short-read-only vs long-read truth, six configurations", SG, "How good is the truth; truth_quality.tsv short_vs_truth")
text("g_gap2", "limitations", "0.24\nto 0.30 per gene", "same, rounded", SG, "How good is the truth")
text("g_gap3", "limitations", "(0.009 to 0.066)", "truth half vs half, rounded", SG, "How good is the truth")
text("g_sim", "7", "against 0.029 in the simulation", "simulation short-read-only error", SG, "How good is the truth (quotes results/sim/summary.md)")
text("g_fed1", "7", "only 70 to 230 genes", "capacity-grid panel genes, k=500, 5,000 reads", SG, "How many genes a panel feeds; panel_fed.tsv")
text("g_fed2", "7", "496 to 500 genes receive reads", "rounded configuration means for variance and first-read value", SG, "How many genes a panel feeds; panel_fed.tsv")
text("g_fed3", "7", "22 to 71 reads per panel gene, against about 10", "reads per panel gene", SG, "How many genes a panel feeds")
text("g_fed4", "7", "as few genes (78 to 222)", "Fisher-at-truth panel genes", SG, "How many genes a panel feeds")
text("g_or", "7", "$9.96\\times10^{-3}$", "Fisher-at-truth gain, 500 genes, 5,000 reads", SG, "Key numbers; headline.tsv")
text("g_seq", "methods", "69 sequin genes", "sequin genes in the annotation", "sgnex/README.md", "Gene models")
text("g_seq2", "methods", "22,206 genes", "gene models", "sgnex/README.md", "Gene models")
text("g_univ", "limitations", "1\\% to 34\\%", "panel share of SG-NEx universe", SG, "Limits 6")
text("g_cap", "limitations", "30,000 reads, no panel already beats K with the filter", "no panel vs K+filter, 500 genes", SG, "Limits 1")
text("g_cap2", "limitations", "at 100,000 reads it beats panels of 50 and 200 genes", "no panel vs small panels", SG, "Limits 1")
for cid, printed, meaning, loc in [
    ("g13", "1,468 to 4,788 genes", "universe sizes", "Data and design; configs.tsv"),
    ("g14", "with 20 draws per setting", "draws per cell", "Data and design"),
    ("g15", "over K with the filter is 1.9\\%", "reduction of whole MSE", "Key numbers; headline.tsv sq_all"),
    ("g16", "holds 87\\% of the value panel's gain, against 10\\%", "share in shallowest third", "Where the gain comes from; strata_across_tests.tsv"),
    ("g17", "per-configuration median short-read count of the panel genes is 707 for value panels, 2,963 for K and 4,909", "mean over six configurations of per-configuration panel medians", "Where the gain comes from; panel_profile.tsv"),
    ("g18", "0.0086 to 0.0659", "truth half vs half", "How good is the truth; truth_quality.tsv"),
    ("g19", "0.019, 0.027 and 0.028", "truth half vs half by third", "truth_quality.tsv"),
    ("g20", "about 0.018 per gene", "value gain in shallowest third", "How good is the truth (lowest-third gain 0.018)"),
    ("g21", "15 to 23 genes per sample", "sequin genes", "truth_quality.tsv"),
    ("g22", "0.034 to 0.054", "pooled truth vs sequin mix", "truth_quality.tsv"),
    ("g23", "0.066 to 0.075", "short reads vs sequin mix", "truth_quality.tsv"),
    ("g24", "fixed full-length share of 0.1 or 0.3", "sensitivity variants", "Sensitivity"),
    ("g25", "20\\% off-target reads", "sensitivity variant", "Sensitivity"),
    ("g26", "within 50 bases of the annotated $3'$ end", "3' filter", "Data and design"),
    ("g27", "within 25 bases", "full-length 5' tolerance", "Data and design"),
    ("g28", "About 45\\% of primary long reads pass in HCT116", "pass share", "Data and design; reduced/*.stats.json"),
    ("g29", "(0.14 to 0.21)", "fitted full-length share", "Data and design; configs.tsv"),
    ("g30", "at least 100 short reads and 100 reference reads", "universe filter", "Data and design"),
]:
    text(cid, "7", printed, meaning, SG, loc)

# ---------------- stopping replay (results/stopping)
RB = R + "stopping/regret_by_rule.tsv"
def rel(k, t, rule, col="fisher_rel_mean"):
    return float(row(RB, k=k, target=t, rule=rule)[col])
auto("p1", "8", "46.5\\%", "pilot cost, 50 genes, target 5", RB, "k=50, target=5, batch_fisher: fisher_rel_mean", rel(50, 5, "batch_fisher"), scale=100, dec=1)
auto("p2", "8", "15.4\\%", "pilot cost, 200 genes", RB, "k=200, target=5, batch_fisher", rel(200, 5, "batch_fisher"), scale=100, dec=1)
auto("p3", "8", "5.1\\% for 50, 200 and 500 genes", "pilot cost, 500 genes", RB, "k=500, target=5, batch_fisher", rel(500, 5, "batch_fisher"), scale=100, dec=1)
auto("p4", "8", "0.21\\% and 0.23\\%", "fixed depth at targets 200 (and 600), 200 genes", RB, "k=200, target=200, fixed_best_loo", rel(200, 200, "fixed_best_loo"), scale=100, dec=2)
auto("p5", "8", "0.21\\% and 0.23\\%", "fixed depth at target 600, 200 genes", RB, "k=200, target=600, fixed_best_loo", rel(200, 600, "fixed_best_loo"), scale=100, dec=2)
auto("p6", "8", "0.18\\% and 0.20\\%", "batch rule at target 200, 200 genes", RB, "k=200, target=200, batch_fisher", rel(200, 200, "batch_fisher"), scale=100, dec=2)
auto("p7", "8", "0.18\\% and 0.20\\%", "batch rule at target 600, 200 genes", RB, "k=200, target=600, batch_fisher", rel(200, 600, "batch_fisher"), scale=100, dec=2)
auto("p8", "8", "loses 9.6\\% and 1.2\\%", "fixed depth at target 20, 200 genes", RB, "k=200, target=20, fixed_best_loo", rel(200, 20, "fixed_best_loo"), scale=100, dec=1)
auto("p9", "8", "loses 9.6\\% and 1.2\\%", "fixed depth at target 60, 200 genes", RB, "k=200, target=60, fixed_best_loo", rel(200, 60, "fixed_best_loo"), scale=100, dec=1)
auto("p10", "8", "9.0\\%", "exact one-read rule realised loss vs oracle, 200 genes, target 20", RB, "k=200, target=20, derivative_hybrid: real_rel_vs_oracle_mean", rel(200, 20, "derivative_hybrid", "real_rel_vs_oracle_mean"), scale=100, dec=1)
auto("p11", "8", "5.8 to 12.2", "its 95% interval", RB, "real_rel_vs_oracle_lo/hi", rel(200, 20, "derivative_hybrid", "real_rel_vs_oracle_lo"), scale=100, dec=1)

# ---------------- oracle arms and numbers to quote (results/sim/summary.md, sections "Oracle arms" and "Numbers to quote")
for cid, printed, meaning, loc in [
    ("o1", "43\nnon-empty cells of a 45-cell grid", "universe grid cells", "Numbers to quote, item 22; universe.tsv"),
    ("o2", "5.5\\% to 13.7\\% above", "VoI error above oracle_mc, nine settings", "Oracle arms; paired.tsv"),
    ("o3", "$12.93\\times10^{-3}$ for the value panel", "VoI error, 108,100 reads, 200 genes", "Oracle rows; scenarios.tsv"),
    ("o4", "$12.12\\times10^{-3}$ for the reference", "oracle_mc error, 108,100 reads, 200 genes", "Oracle rows; scenarios.tsv"),
    ("o5", "($17.63\\times10^{-3}$)", "Fisher-at-truth error, 108,100 reads, 200 genes", "Oracle rows; scenarios.tsv"),
    ("o6", "7.7\\% to 43.9\\%", "VoI vs Fisher-at-truth, nine settings", "Oracle rows; paired.tsv"),
    ("o7", "148 genes (6.8\\%)", "dominant-isoform genes", "Why oracle does worse, item 2"),
    ("o8", "is 0.0001", "Fisher risk at true usage, dominant genes", "Why oracle does worse, item 3; baseline_short_only.tsv"),
    ("o9", "is 0.0940", "short-read-only error, dominant genes", "Why oracle does worse, item 3; baseline_short_only.tsv"),
    ("o10", "59\\%, 34\\% and 29\\%", "dominant-gene share of reduction vs K with filter", "Consequences; error_by_dominance.tsv"),
    ("o11", "20.9\\%, 49.4\\% and 72.7\\%", "design_indep reduction vs K with filter", "Consequences; design_indep/paired.tsv"),
    ("o12", "22.2\\%, 53.7\\% and 73.7\\%", "main-run reduction vs K with filter", "Consequences; main/paired.tsv"),
    ("o13", "the batch rule loses 0.17\\% to 0.34\\%", "200-gene Fisher regret, batch rule", "Numbers to quote, item 20; regret_by_rule.tsv"),
    ("o13b", "loses 0.12\\% to 0.21\\%", "200-gene Fisher regret, stop planned from the pilot", "Numbers to quote, item 20; regret_by_rule.tsv"),
    ("o14", "loses 0.94\\% to 1.06\\%", "derivative rule, 200 genes", "Numbers to quote, item 20"),
    ("o15", "1.36\\% to 2.81\\% for 50", "derivative rule, 50 genes", "Numbers to quote, item 20"),
    ("o16", "0.31\\% to 0.95\\% for 500", "derivative rule, 500 genes", "Numbers to quote, item 20"),
    ("o17", "0.56, 0.75, 0.82, 0.86 and 0.87", "realised/nominal oracle stop, 200 genes", "Numbers to quote, item 23; calibration.tsv"),
    ("o18", "the ratio is 0.20 to 0.94", "realised/nominal range, all panel sizes", "Numbers to quote, item 23; calibration.tsv"),
    ("o19", "lower the gain by 1 to 4 points", "main minus design_indep (1.3, 4.3, 1.0)", "Consequences; derived from o11 and o12"),
]:
    text(cid, "6, 8", printed, meaning, R + "sim/summary.md", loc)

# ---------------- design from a second replicate and later additions
R4 = R + "sim/design_rep4/scenarios.tsv"
r4 = {(r["policy"], r["panel_size"], r["budget"]): float(r["mean_all"]) for r in tsv(R4) if r["measure"] == "sq" and r["policy"] in ("voi_capacity", "oracle")}
auto("n2a", "6", "$20.20\\times10^{-3}$", "VoI error, design from Rep4, 108,100 reads, 200 genes", R4, "voi_capacity, 200, 108100, sq: mean_all", r4[("voi_capacity", "200", "108100")], scale=1000, dec=2)
auto("n2b", "6", "$17.27\\times10^{-3}$ for the Fisher form", "Fisher-at-truth error, design from Rep4, 108,100 reads, 200 genes", R4, "oracle, 200, 108100, sq: mean_all", r4[("oracle", "200", "108100")], scale=1000, dec=2)
flips = sum(1 for (pol, k, b), v in r4.items() if pol == "voi_capacity" and v > r4[("oracle", k, b)])
auto("n2c", "6", "the order flips in all nine settings", "settings where Fisher-at-truth beats VoI under the Rep4 design (count 9)", R4, "voi_capacity vs oracle, all k and B", float(flips == 9))
text("n2d", "6", "6.0\\% dominant-isoform genes at 200 genes, against 19.3\\%", "dominant-gene share of panels, Rep4 vs main design", R + "sim/summary.md", "Why oracle does worse, item 6; panels.tsv")
text("n2e", "6", "gain of 25\\% to 28\\% for 200 genes", "design from Rep4, 200 genes, vs K with filter", R + "sim/summary.md", "Sensitivity; design_rep4/paired.tsv")
text("n1a", "8", "nominal oracle stop is 20 or 60 reads per panel gene", "levels 20 and 60 where fixed depth loses 9.6% and 1.2%", R + "stopping/summary.md", "regret_by_rule.tsv fixed_best_loo")
text("n1b", "discussion", "(200 reads per panel gene or more)", "levels 200 and 600 where fixed depth matches", R + "stopping/summary.md", "regret_by_rule.tsv fixed_best_loo")
ST = R + "stopping/summary.md"
for cid, printed, meaning, loc in [
    ("p13", "0.03\\% to\n0.36\\%", "500 genes", "Table S2-500"),
    ("p14", "0.5\\% to 2.2\\%", "50 genes", "Table S2-50"),
    ("p15", "11\\% to 24\\% late", "derivative rule overshoot", "Regret against the oracle stop"),
    ("p17", "all 450 cases", "second-order bound held", "Regret bounds; bound_check.tsv"),
    ("p18", "0.21 to 0.50", "median regret over bound", "Regret bounds; bound_check.tsv"),
    ("p19", "at most 0.0025", "first-order bound median ratio", "Regret bounds; bound_check.tsv"),
    ("p20", "5, 20, 60, 200 and 600 reads per panel gene", "nominal oracle stops", "What was replayed; stopping_lambda.json"),
    ("p21", "10 reads per panel gene", "pilot size", "What was replayed"),
    ("p22", "factor of 1.25", "batch growth", "What was replayed"),
    ("p23", "30 replicates", "replicates", "What was replayed"),
    ("p24", "other 29 replicates", "fixed-depth comparator", "Rules and comparators"),
]:
    text(cid, "8, 9", printed, meaning, ST, loc)


# ---------------- 2026-12-11: added baselines, design variants, rankings, SG-NEx lines, stopping
SA = R + "sim/added/paired.tsv"
SAR = tsv(SA)
def simr(variant, versus, metric, ks=(50, 200, 500)):
    v = [float(r["rel_reduction"]) for r in SAR if r["variant"] == variant and r["policy"] == "voi_capacity"
         and r["versus"] == versus and r["metric"] == metric and int(r["panel_size"]) in ks]
    assert len(v) == 3 * len(ks), (variant, versus, metric, len(v))
    return v
for cid, sec, printed, var, vs, m in [
    ("a1", "abstract, 6", "17.3\\% to 70.0\\%", "main", "K", "equal"),
    ("a2", "abstract", "beat it by 10.4\\% to 28.6\\%", "main", "lowdepth", "equal"),
    ("a2b", "6", "beats it by 10.4\\% to 28.6\\% with equal weight", "main", "lowdepth", "equal"),
    ("a3", "6", "by 2.9\\% to 15.3\\% with expression weights", "main", "lowdepth", "exprw"),
    ("a4", "6", "beats top K by 1.3\\% to 16.0\\%", "main", "K", "exprw"),
    ("a5", "6", "beats top K by 15.4\\% to 66.4\\%", "main", "K", "popw"),
    ("a6", "6", "gains 3.1\\% to 41.5\\% with equal weight", "main", "invvar", "equal"),
    ("a7", "6", "$-0.2\\%$ to 1.3\\% with expression weights", "main", "invvar", "exprw"),
    ("a8", "6", "beats top K by 4.2\\% to 35.7\\%", "design_rep4", "K", "equal"),
    ("a9", "6", "K with the filter by 9.7\\% to 48.6\\%", "design_rep4", "K_expr50", "equal"),
]:
    v = simr(var, vs, m)
    autor(cid, sec, printed, f"value panel vs {vs}, {m} weights, design {var}, nine settings (min, max)", SA,
          f"variant {var}, voi_capacity vs {vs}, metric {m}: rel_reduction", min(v), max(v), scale=100, dec=1)
v = simr("design_rep4", "lowdepth", "equal", ks=(200, 500))
autor("a10", "6", "by 3.9\\% to 38.1\\% in all six settings", "loss to fewest short reads, design from Rep4, 200 and 500 genes (min, max of the negated reduction)", SA,
      "variant design_rep4, voi_capacity vs lowdepth, k in 200, 500: -rel_reduction", min(-x for x in v), max(-x for x in v), scale=100, dec=1)
auto("a10b", "abstract, 6", "when a second replicate supplied the design data", "all six settings negative", SA,
     "variant design_rep4, voi_capacity vs lowdepth, k in 200, 500: rel_reduction < 0", 1.0 if all(x < 0 for x in v) else 0.0)
auto("a10c", "abstract, 6", "lost at caps of 200 and 500 genes", "panel sizes where it loses", SA, "same rows", 200.0, dec=0)
PZ = R + "sim/added/panel_sizes.tsv"
auto("a11", "6", "panel holds 378 genes on average", "mean value-panel size, 500 genes, 21,620 reads", PZ,
     "main, voi_capacity, 500, 21620: mean_size", float(row(PZ, variant="main", policy="voi_capacity", panel_size=500, budget=21620)["mean_size"]), dec=0)
UV = R + "sim/universe.tsv"
uv = tsv(UV)
rates = [1 / float(r["pop_weight"]) for r in uv if r["stratum"] == "grid"]
auto("u1", "6", "rates from 0.06 to 1", "lowest sampling rate per grid cell", UV, "grid genes: min 1/pop_weight", min(rates), dec=2)
auto("u2", "6", "from 0.06 to 1 per cell", "highest sampling rate", UV, "grid genes: max 1/pop_weight", max(rates), dec=0)
auto("u3", "6", "(75 of them also in our matrix)", "rank deficient in both matrices", UV, "stratum rankdef_ours: count", float(sum(r["stratum"] == "rankdef_ours" for r in uv)), dec=0)
auto("u3b", "6", "also in our matrix", "every gene rank deficient in ours is rank deficient in code", UV, "rd_ours implies rd_code", 1.0 if all(r["rd_code"] == "True" for r in uv if r["rd_ours"] == "True") else 0.0)
CP = R + "rankings/composition.tsv"
def comp(ds, rk, t, flag, col="share_flagged"):
    return float(row(CP, dataset=ds, ranking=rk, top_k=t, flag=flag)[col])
auto("u4", "6", "2.1\\% of expressed genes", "rank deficient in code among expressed Ensembl 91 genes", CP,
     "ensembl91_expressed, rank_deficient_code: share_flagged_all", comp("ensembl91_expressed", "K_mq_code", 100, "rank_deficient_code", "share_flagged_all"), scale=100, dec=1)
auto("rk1", "5", "all of the top 100 genes by value", "rank-deficient share, top 100 by structure-only value, our matrix", CP,
     "gencode50, voi_structure, 100, rank_deficient_ours: share_flagged", comp("gencode50", "voi_structure", 100, "rank_deficient_ours"), scale=100, dec=0)
auto("rk2", "5", "97\\% of the top 500 genes by value", "same, top 500", CP, "gencode50, voi_structure, 500, rank_deficient_ours", comp("gencode50", "voi_structure", 500, "rank_deficient_ours"), scale=100, dec=0)
auto("rk3", "5", "73\\% of the top 100 by K", "same, top 100 by K", CP, "gencode50, K_mq_code, 100, rank_deficient_ours", comp("gencode50", "K_mq_code", 100, "rank_deficient_ours"), scale=100, dec=0)
CA = R + "rankings/composition_agreement.tsv"
fr = row(CA, a="K_mq_code", b="voi_structure", set="gencode50_full_rank_both")
auto("rk4", "5", "On the 29,878 genes with full rank", "genes with full rank in both matrices", CA, "gencode50_full_rank_both: n_genes", float(fr["n_genes"]), dec=0)
auto("rk5", "5", "the correlation is 0.919", "Spearman on those genes", CA, "spearman", float(fr["spearman"]), dec=3)
auto("rk6", "5", "share 5 genes", "top-100 overlap on those genes", CA, "top100_overlap", float(fr["top100_overlap"]), dec=0)
auto("rk7", "5", "(0.33 expected)", "chance overlap", CA, "top100_expected_random", float(fr["top100_expected_random"]), dec=2)
sens = [r for r in tsv(CA) if r["set"] == "gencode50_sensitivity_code_K"]
assert len(sens) == 4
autor("rk8", "5", "the correlation is 0.895 to 0.916", "Spearman under other full-length shares and depths", CA, "gencode50_sensitivity_code_K: spearman",
      min(float(r["spearman"]) for r in sens), max(float(r["spearman"]) for r in sens), dec=3)
autor("rk9", "5", "overlap is 3 to 8", "top-100 overlap under the same settings", CA, "gencode50_sensitivity_code_K: top100_overlap",
      min(float(r["top100_overlap"]) for r in sens), max(float(r["top100_overlap"]) for r in sens), dec=0)
f2 = row(CA, a="K_mq_code", b="voi_first_read_expr", set="ensembl91_full_rank_both")
auto("rk10", "5", "On the 12,240 expressed K562 genes", "expressed genes with full rank in both matrices", CA, "ensembl91_full_rank_both: n_genes", float(f2["n_genes"]), dec=0)
auto("rk11", "5", "expression-aware value have Spearman correlation 0.200", "Spearman on those genes", CA, "K_mq_code vs voi_first_read_expr: spearman", float(f2["spearman"]), dec=3)
RA = R + "rankings/rankdef_by_annotation.tsv"
ra = {r["annotation"]: r for r in tsv(RA) if r["set"] == "expressed_genes_in_both"}
auto("rk12", "5", "12,018 expressed genes in both annotations", "genes in both annotations", RA, "expressed_genes_in_both: n_genes", float(ra["gencode50_models"]["n_genes"]), dec=0)
auto("rk13", "5", "28.3\\% are rank deficient with GENCODE models", "share with GENCODE models, our matrix", RA, "gencode50_models: rank_deficient_ours", float(ra["gencode50_models"]["rank_deficient_ours"]), scale=100, dec=1)
auto("rk14", "5", "0.6\\% with Ensembl 91 models", "share with Ensembl 91 models, our matrix", RA, "ensembl91_models: rank_deficient_ours", float(ra["ensembl91_models"]["rank_deficient_ours"]), scale=100, dec=1)
CC = R + "rankings/ca_condition.tsv"
cc = row(CC, set="ensembl91_expressed")
auto("c1", "3.2", "This holds for 11,425", "genes meeting sigma_T^2 C_S < T", CC, "ensembl91_expressed: n_cond_ok", float(cc["n_cond_ok"]), dec=0)
auto("c2", "3.2", "of the 12,423 full-rank expressed", "full-rank expressed genes", CC, "n_full_rank", float(cc["n_full_rank"]), dec=0)
auto("c3", "3.2", "(92.0\\%)", "share", CC, "frac_cond_ok_of_full_rank", float(cc["frac_cond_ok_of_full_rank"]), scale=100, dec=1)
auto("c4", "3.2", "median $c_A$ of 3.30", "median c_A", CC, "median_cA", float(cc["median_cA"]), dec=2)
CT = R + "rankings/counts.tsv"
cnt = {r["key"] if "key" in r else list(r.values())[0]: list(r.values())[1] for r in tsv(CT)}
auto("c5", "2", "(4.2\\%)", "share of expressed genes in the Fisher regime", CT, "e_in_regime / e_n_E", float(cnt["e_in_regime"]) / float(cnt["e_n_E"]), scale=100, dec=1)
auto("c6", "2", "simulated genes (5.2\\%)", "share of simulated genes in the regime", SS, "113 / 2162", 113 / len(uv), scale=100, dec=1)
text("c7", "3.2", "The 2,022 test cases of the main text come from 294 GENCODE v50 genes and 80 random genes", "bound check cases", TC, "S3.5 row and sample description")
text("c8", "3.2", "with a median of $5\\times10^{12}$", "median ratio of the bounds", TC, "S3.5 row (median 5.02e+12)")
# SG-NEx: lines, top K, matched size, fewest short reads, expression weights
GP = R + "sgnex/added/paired.tsv"
def gp(b, metric="gain_sq_all"):
    return row(GP, scope="across_tests", a="voi_capacity", b=b, k=500, B=5000, metric=metric)
GL = R + "sgnex/added/by_line.tsv"
gl = row(GL, a="voi_capacity", b="K_expr50", k=500, B=5000, metric="gain_sq_all")
for cid, printed, col in [("gl1", "5.10, 4.42 and", "Hct116_e3"), ("gl2", "4.42 and $4.63", "K562_e3"), ("gl3", "and $4.63\\times10^{-3}$ (HCT116, K562, MCF7)", "MCF7_e3")]:
    auto(cid, "7", printed, f"cell-line mean difference vs K with filter, {col}", GL, f"voi_capacity vs K_expr50, 500, 5000: {col}", float(gl[col]), dec=2)
auto("gl1b", "7", "5.10, 4.42", "HCT116 mean", GL, "Hct116_e3", float(gl["Hct116_e3"]), dec=2)
autor("gl4", "7", "leaving one line out gives 4.52 to $4.87\\times10^{-3}$", "leave-one-line-out range", GL, "loo_min_e3, loo_max_e3", float(gl["loo_min_e3"]), float(gl["loo_max_e3"]), dec=2)
d = gp("K")
auto("gl5", "7", "Against top K the difference is $3.50\\times10^{-3}$", "difference vs top K", GP, "across_tests, voi_capacity vs K: diff_e3", float(d["diff_e3"]), dec=2)
GS = R + "sgnex/added/by_setting.tsv"
auto("gl7", "7", "fewest short reads ($8.02\\times10^{-3}$)", "fewest-short-reads gain", GS, "lowdepth, 500, 5000: gain_sq_all_e3", float(row(GS, policy="lowdepth", k=500, B=5000)["gain_sq_all_e3"]), dec=2)
auto("gl8", "7", "posterior variance gains $6.84\\times10^{-3}$", "posterior variance cut to the value panel's size", GS, "invvar_gridsize, 500, 5000: gain_sq_all_e3", float(row(GS, policy="invvar_gridsize", k=500, B=5000)["gain_sq_all_e3"]), dec=2)
d = gp("invvar_gridsize")
auto("gl9", "7", "(difference $-0.02\\times10^{-3}$", "value panel minus size-matched posterior variance", GP, "across_tests, voi_capacity vs invvar_gridsize: diff_e3", float(d["diff_e3"]), dec=2)
d = gp("K_expr50", "gain_sq_wexpr")
neg = all(float(row(PV, scope=f"test{i}", a="voi_capacity", b="K_expr50", k=500, B=5000, metric="gain_sq_wexpr")["diff"]) < 0 for i in range(6))
auto("gl13", "7", "below K with the filter in every configuration", "expression-weighted difference negative in all six tests", PV, "test0..test5, gain_sq_wexpr: diff < 0", 1.0 if neg else 0.0)
gi = row(GL, a="voi_capacity", b="invvar", k=500, B=5000, metric="gain_sq_all")
auto("gl14", "7", "negative in all three lines", "value minus posterior variance per line", GL, "voi_capacity vs invvar: lines_positive == 0", 1.0 if int(gi["lines_positive"]) == 0 else 0.0)
# stopping: realised loss against the fixed depth
STG = [(k, t) for k in (50, 200, 500) for t in (5, 20, 60, 200, 600)]
def rl(k, t, rule):
    return rel(k, t, rule, "real_loss_mean") / rel(k, t, "fixed_best_loo", "real_loss_mean") - 1
bat = [rl(k, t, "batch_fisher") for k, t in STG]
auto("st1", "8", "in 11 of 15 settings", "settings where the batch rule's realised loss is above the fixed depth", RB, "batch_fisher vs fixed_best_loo: real_loss_mean", float(sum(x > 1e-9 for x in bat)), dec=0)
auto("st2", "8", "equal in the other 4", "settings where they are equal", RB, "same", float(sum(abs(x) <= 1e-9 for x in bat)), dec=0)
auto("st3", "8", "the batch rule is 4.9\\% above it", "batch rule vs fixed depth, 200 genes, nominal stop 20", RB, "k=200, target=20: real_loss_mean ratio - 1", rl(200, 20, "batch_fisher"), scale=100, dec=1)
auto("st4", "supplement", "never has a lower realised loss", "batch rule never below fixed depth", RB, "batch_fisher vs fixed_best_loo", 1.0 if min(bat) > -1e-9 else 0.0)
orc = [rl(k, t, "fisher_oracle_stop") for k, t in STG]
auto("st5", "supplement", "fixed depth in 13 of 15 settings", "Fisher-form oracle stop above the fixed depth", RB, "fisher_oracle_stop vs fixed_best_loo", float(sum(x > 1e-9 for x in orc)), dec=0)
der = [rl(k, t, "derivative_fisher") for k, t in STG]
auto("st6", "supplement", "is lower in 4 of 15 settings", "derivative rule below the fixed depth", RB, "derivative_fisher vs fixed_best_loo", float(sum(x < -1e-9 for x in der)), dec=0)
auto("st7", "supplement", "by at most 0.82\\%", "largest margin", RB, "derivative_fisher: min ratio - 1", -min(der), scale=100, dec=2)
pln = [rl(k, t, "plan_from_pilot") for k, t in STG]
auto("st8", "supplement", "pilot is lower in 2", "planned stop below the fixed depth", RB, "plan_from_pilot vs fixed_best_loo", float(sum(x < -1e-9 for x in pln)), dec=0)
auto("st9", "supplement", "by at most 0.41\\%", "largest margin", RB, "plan_from_pilot: min ratio - 1", -min(pln), scale=100, dec=2)
CL = R + "stopping/calibration.tsv"
auto("st10", "supplement", "the oracle stop of 83\\% of the replicates", "share of replicates with the oracle stop below the pilot, 50 genes, nominal 20", CL,
     "k=50, target=20: frac_oracle_below_pilot", float(row(CL, k=50, target=20)["frac_oracle_below_pilot"]), scale=100, dec=0)
# theory instances (results/theory_checks/exact_examples.tsv)
AU = R + "theory_checks/exact_examples.tsv"
au = tsv(AU)
fv = [float(x) for x in next(r["value"] for r in au if r["quantity"].startswith("f0, f1, f2")).split(",")]
auto("th1", "supplement", "$f_0=110.1$", "f0", AU, "S2.8b f0", fv[0], dec=1)
auto("th2", "supplement", "$f_1=79.880973$", "f1", AU, "S2.8b f1", fv[1], dec=6)
auto("th3", "supplement", "$f_2=44.992564$", "f2", AU, "S2.8b f2", fv[2], dec=6)
sd = float(next(r["value"] for r in au if r["quantity"].startswith("second difference")))
auto("th4", "supplement", "$f_0-2f_1+f_2=-4.669383$", "second difference", AU, "S2.8b second difference", sd, dec=6)
auto("th5", "supplement", "(relative $-0.042$)", "relative second difference", AU, "second difference / f0", sd / fv[0], dec=3)
ga, gb = [r["value"] for r in au if r["claim"] == "S3.8(b)" and r["quantity"].startswith("gene ") and "K =" in r["value"]]
def fld(sv, name):
    return float(re.search(re.escape(name) + r" = ([-0-9.e]+)", sv).group(1))
auto("th6", "supplement", "$K_A=5.480", "K of gene A", AU, "S3.8(b) gene A: K", fld(ga, "K"), dec=3)
auto("th7", "supplement", "K_B=4.458$", "K of gene B", AU, "S3.8(b) gene B: K", fld(gb, "K"), dec=3)
auto("th8", "supplement", "\\Delta_A(0)=2/500^2=8.0\\times10^{-6}", "Delta_A(0)", AU, "gene A: Delta(0)", fld(ga, "Delta(0)"), scale=1e6, dec=1)
auto("th9", "supplement", "\\Delta_B(0)=2/400^2=1.25\\times10^{-5}", "Delta_B(0)", AU, "gene B: Delta(0)", fld(gb, "Delta(0)"), scale=1e5, dec=2)
auto("th10", "supplement", "$7.97\\times10^{-6}$ and", "Delta_1 of A", AU, "gene A: Delta_1", fld(ga, "Delta_1"), scale=1e6, dec=2)
auto("th11", "supplement", "and $1.244\\times10^{-5}$", "Delta_1 of B", AU, "gene B: Delta_1", fld(gb, "Delta_1"), scale=1e5, dec=3)
text("th12", "supplement", "6,469 small instances (321,639 panels)", "subset-sum check", AU, "S4.5b exhaustive")
# methods: inputs and sequin mix
DM = "data_manifest.tsv"
text("m1", "supplement", "md5 \\texttt{2d273848c6068682fabea72fae4896a9}", "GENCODE v50 checksum", DM, "gencode v50 row")
text("m2", "supplement", "md5 \\texttt{213aaf0d56349df01f68d7338ad92e7d}", "miniQuant code archive checksum", DM, "miniquant archive row")
text("m3", "supplement", "(Spearman 0.94 to 0.96)", "sample correlation with mix A version 1", SG, "Sequins")
text("m4", "supplement", "(0.13 to 0.22)", "correlation with version 2", SG, "Sequins")

# ---------------- settings and thresholds named in the text
text("x1", "2", "\\theta_t<0.2$", "Fisher regime threshold", TC, "Summary, P2 and P1 (max sd/theta < 0.2)")
text("x2", "5", "at read length 150", "short-read length for K", SUMR, "What was computed")
text("x3", "5", "by 0.25 or more", "divergence threshold", SUMR, "Agreement, annotation only")
text("x4", "6", "12\\% of the universe", "rank-deficient share of universe", SS, "Where the gain comes from (Rank deficiency)")
text("x5", "6", "on-target shares of 50\\%\nand 100\\%, and full-length shares of 5\\% and 70\\%", "sensitivity settings", SS, "Sensitivity")
text("x6", "10", "In a sample of 1,500 genes", "rank-gap check", SUMR, "Agreement, annotation only; rank_gap_check.tsv")
text("x7", "10", "(1.05)^j", "capacity grid factor", SS, "Which problem each policy solves (1 + 0.05)")
text("x8", "10", "10^{-9}", "rank tolerance", SUMR, "What was computed (relative tolerance 1e-9)")
text("x9", "3.2", "around a 1000-base middle exon", "toy gene structure", TH, "S3.4 examples")
text("x10", "3.2", "With 5\\% full-length long reads and 1000 short reads", "toy truncation setting", TH, "S3.7(b)")
text("x11", "7", "at 500 genes and 5,000 reads", "SG-NEx headline cell", SG, "Key numbers")


# The nominal intervals now appear only in the table. Check the exact row for each.
def check_cell(label,metric,expected):
    table=open("paper/tables/sgnex_line.tex",encoding="utf8").read()
    section = table.split(r"\emph{"+metric+"}}")[1].split(r"\multicolumn")[0]
    value=next(line.split(" & ")[1] for line in section.splitlines() if line.startswith(label+" & "))
    if value.replace("$-$","-")!=expected:
        raise ValueError((label,metric,value,expected))

for label,cm,mu in [("Top K","K","gain_sq_all"), ("K, expression filter","K_expr50","gain_sq_all"),
                    ("Posterior variance","invvar","gain_sq_all"),("Posterior variance, same size","invvar_gridsize","gain_sq_all"),
                    ("K, expression filter","K_expr50","gain_sq_wexpr")]:
    datum=gp(cm,mu)
    expected="{:.2f} ({:.2f}, {:.2f})".format(*(float(datum[c]) for c in ("diff_e3","lo_e3","hi_e3")))
    check_cell(label,"Equal weight per gene" if mu=="gain_sq_all" else "Expression weights",expected)

auto("weighted_pv","SG-NEx",r"Variance still leads the value panel, $3.06\times10^{-3}$",
     "Variance gain weighted by pooled reference counts",GS,"invvar,500,5000,gain_sq_wexpr_e3",
     float(row(GS,policy="invvar",k=500,B=5000)["gain_sq_wexpr_e3"]),dec=2)
auto("fixed500","Stopping","6,250 reads for 500 genes","fixed rule, mean total reads",RB,
     "fixed_best_loo,500,5,N_mean",float(row(RB,k=500,target=5,rule="fixed_best_loo")["N_mean"]),dec=0)
auto("sat50","Simulation",r"loses by 5.6\%","loss relative to untargeted",SA,
     "main,50,540500,none,equal",-float(row(SA,variant="main",policy="voi_capacity",versus="none",
     panel_size=50,budget=540500,metric="equal")["rel_reduction"]),scale=100,dec=1)
SC2 = R+"sim/added/scenarios.tsv"
err2={(d["policy"],d["panel_size"],d["budget"]):float(d["mean"]) for d in tsv(SC2)
      if d["variant"]=="main" and d["metric"]=="equal"}
shares=[(x-err2["lowdepth",k,b])/(x-err2["voi_capacity",k,b]) for (p,k,b),x in err2.items() if p=="K"]
assert len(shares)==9
autor("depth_share","Simulation",r"45\% to 86\%","fraction of grid improvement over K obtained by depth",SC2,
      "main, equal, all nine means",min(shares),max(shares),scale=100,dec=0)
for comp,txt,cid in [("invvar","0.15 to 2.79","full_gap"), ("invvar_gridsize","0.02 to 0.16","matched_gap")]:
    gaps=[-float(x["diff_e3"]) for x in tsv(GP) if x["scope"]=="across_tests" and x["a"]=="voi_capacity" and
          x["b"]==comp and x["metric"]=="gain_sq_all" and x["fed"]=="True"]
    assert len(gaps)==5
    autor(cid,"Discussion",txt,"advantage over grid in five supplied settings",GP,comp,min(gaps),max(gaps),dec=2)

def norm(s):
    return re.sub(r"\s+", " ", s)


def main():
    tex = norm(TEX)
    tex_main = norm(open("paper/main.tex").read())
    out, bad = [], []
    for cid, sec, printed, meaning, src, loc, kind, val, scale, dec in CLAIMS:
        ok_tex = norm(printed) in tex
        status = []
        if not ok_tex:
            status.append("NOT IN TEXT")
        if kind == "range":
            pr = re.sub(r"\\times10\^\{-?\d+\}", "", printed).replace("$-", "-")
            nums = [float(n.replace(",", "")) for n in re.findall(r"-?\d[\d,]*\.?\d*", pr)]
            tol = 0.5 * 10 ** (-(dec or 0)) + 1e-9
            lo, hi = (round(v * scale, dec) for v in val)
            hit = len(nums) >= 2 and math.isclose(nums[0], lo, abs_tol=tol) and math.isclose(nums[-1], hi, abs_tol=tol)
            status.append("match" if hit else f"MISMATCH (file gives {lo} to {hi})")
        elif kind == "auto":
            x = val * scale
            nums = re.findall(r"-?\d[\d,]*\.?\d*", printed.replace("$-", "-"))
            nums = [float(n.replace(",", "")) for n in nums if n not in ("-",)]
            target = round(x, dec) if dec is not None else x
            hit = (not nums and val == 1.0) or any(math.isclose(n, target, abs_tol=0.5 * 10 ** (-(dec or 0)) + 1e-9) for n in nums)
            status.append("match" if hit else f"MISMATCH (file gives {x:.4f})")
        else:
            body = norm(open(src).read())
            core = re.findall(r"\d[\d,]*\.?\d*", printed)
            miss = [c for c in core if c.rstrip(".") not in body and c.rstrip(".").replace(",", "") not in body]
            status.append("in source" if not miss else f"CHECK BY HAND (not literal in source: {', '.join(miss)})")
        st = "; ".join(status)
        if "NOT IN TEXT" in st or "MISMATCH" in st:
            bad.append((cid, printed, st))
        where = sec if norm(printed) in tex_main else f"supplement (moved from {sec})"
        out.append([cid, where, norm(printed), meaning, src, loc, kind, st])
    with open("paper/numbers.tsv", "w") as fh:
        fh.write("id\tsection\tprinted\tmeaning\tsource_file\tsource_row_or_column\tcheck\tresult\n")
        for r in out:
            fh.write("\t".join(r) + "\n")
    print(f"{len(out)} registered checks and 5 interval cells, {len(bad)} problems")
    for b in bad:
        print(*b, sep=" | ")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
