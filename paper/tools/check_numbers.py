#!/usr/bin/env python3
"""Check every number of paper/main.tex against the result files and write paper/numbers.tsv.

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


def text(cid, sec, printed, meaning, src, loc):
    CLAIMS.append((cid, sec, printed, meaning, src, loc, "text", None, 1, None))


# ---------------- rankings (results/rankings)
AG = R + "rankings/agreement.tsv"
g = row(AG, a="K_mq_code", b="voi_structure_L150_f30_n1000", set="gencode50_multi_isoform")
auto("r1", "abstract, 5", "35,205", "GENCODE v50 genes with K and value", AG, "gencode50_multi_isoform: n_genes", float(g["n_genes"]), dec=0)
auto("r2", "abstract, 5", "0.911", "Spearman K vs structure-only value", AG, "gencode50_multi_isoform: spearman", float(g["spearman"]), dec=3)
auto("r3", "abstract, 5", "share only 6 of their top 100", "top-100 overlap", AG, "top100_overlap", float(g["top100_overlap"]), dec=0)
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
text("t3", "3.2", "1189 of 200000", "violations of the lower bound without c_A^{-2}", TC, "Summary, P3")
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
pm_ex = [r for r in tsv(PM) if r["policy"] == "voi_capacity" and r["versus"] == "K_expr50" and r["metric"] == "exprw" and r["measure"] == "sq" and r.get("variant", "main") == "main"]
DR4 = R + "sim/design_rep4/paired.tsv"
dr4 = [float(r["rel_reduction"]) for r in tsv(DR4) if r["policy"] == "voi_capacity" and r["versus"] == "K_expr50" and r["measure"] == "sq"]
assert len(dr4) == 9
auto("s1r", "abstract", "(10\\%", "min reduction vs K with filter, design from Rep4, 9 settings", DR4, "voi_capacity vs K_expr50, sq: min rel_reduction", min(dr4), scale=100, dec=0)
auto("s2r", "abstract", "to 49\\% with a second-replicate", "max reduction vs K with filter, design from Rep4, 9 settings", DR4, "voi_capacity vs K_expr50, sq: max rel_reduction", max(dr4), scale=100, dec=0)
auto("s1e", "abstract", "design, 2.3\\%", "min expression-weighted reduction vs K with filter", PM, "voi_capacity vs K_expr50, metric exprw: min rel_reduction", min(float(r["rel_reduction"]) for r in pm_ex), scale=100, dec=1)
auto("s2e", "abstract", "to 22.2\\% with\nexpression weights)", "max expression-weighted reduction vs K with filter", PM, "voi_capacity vs K_expr50, metric exprw: max rel_reduction", max(float(r["rel_reduction"]) for r in pm_ex), scale=100, dec=1)
SIMS = R + "sim/summary.md"
text("s_pilot", "limitations", "17\\% (50 genes), 43\\% to 46\\% (200 genes) and 56\\% to 71\\% (500 genes)", "pilot10 design, gain vs K with filter", SIMS, "Sensitivity, pilot10 bullet")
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
auto("g7", "7", "4.03", "lower 95% bound", PV, "lo", float(d["lo"]), scale=1000, dec=2)
auto("g8", "7", "5.63\\times10^{-3}", "upper 95% bound", PV, "hi", float(d["hi"]), scale=1000, dec=2)
d2 = row(PV, scope="across_tests", a="voi_capacity", b="invvar", k=500, B=5000, metric="gain_sq_all")
auto("g9", "7", "-2.79\\times10^{-3}", "capacity grid minus posterior variance", PV, "across_tests, voi_capacity vs invvar: diff", float(d2["diff"]), scale=1000, dec=2)
auto("g10", "7", "-4.72", "lower bound", PV, "lo", float(d2["lo"]), scale=1000, dec=2)
auto("g11", "7", "-0.86\\times10^{-3}", "upper bound", PV, "hi", float(d2["hi"]), scale=1000, dec=2)
pos = all(float(row(PV, scope=f"test{i}", a="voi_capacity", b="K_expr50", k=500, B=5000, metric="gain_sq_all")["diff"]) > 0 for i in range(6))
auto("g12", "7", "positive in every configuration", "sign in all six tests", PV, "test0..test5 diff > 0", 1.0 if pos else 0.0, dec=0)
SG = R + "sgnex/summary.md"
text("g_gap", "7", "0.237 to 0.305", "short-read-only vs long-read truth, six configurations", SG, "How good is the truth; truth_quality.tsv short_vs_truth")
text("g_gap2", "limitations", "0.24\nto 0.30 per gene", "same, rounded", SG, "How good is the truth")
text("g_gap3", "limitations", "(0.009 to 0.066)", "truth half vs half, rounded", SG, "How good is the truth")
text("g_sim", "7", "against 0.029 in the simulation", "simulation short-read-only error", SG, "How good is the truth (quotes results/sim/summary.md)")
text("g_fed1", "7", "only 70 to 230 genes", "capacity-grid panel genes, k=500, 5,000 reads", SG, "How many genes a panel feeds; panel_fed.tsv")
text("g_fed2", "7", "496 to 500 genes receive reads", "posterior variance and first-read value", SG, "How many genes a panel feeds; panel_fed.tsv")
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
    ("g14", "with 20 draws\nper cell", "draws per cell", "Data and design"),
    ("g15", "this is 1.9\\%", "reduction of whole MSE", "Key numbers; headline.tsv sq_all"),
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
    ("g30", "at least 100 short reads and 100 truth reads", "universe filter", "Data and design"),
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
    ("o13", "0.17\\% to 0.34\\% (batch rule) and 0.12\\% to 0.21\\% (planned stop)", "200-gene Fisher regret", "Numbers to quote, item 20; regret_by_rule.tsv"),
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
        if kind == "auto":
            x = val * scale
            nums = re.findall(r"-?\d[\d,]*\.?\d*", printed.replace("$-", "-"))
            nums = [float(n.replace(",", "")) for n in nums if n not in ("-",)]
            target = round(x, dec) if dec is not None else x
            hit = (not nums and val == 1.0) or any(math.isclose(n, target, abs_tol=0.5 * 10 ** (-(dec or 0)) + 1e-9) for n in nums)
            status.append("match" if hit else f"MISMATCH (file gives {x:.4f})")
        else:
            body = norm(open(src).read())
            core = re.findall(r"\d[\d,]*\.?\d*", printed)
            miss = [c for c in core if c.rstrip(".") not in body]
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
    print(f"{len(out)} claims, {len(bad)} problems")
    for b in bad:
        print(*b, sep=" | ")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
