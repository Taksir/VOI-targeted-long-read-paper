# Prior results that touch our statements

Read on 2026-12-10. Full text came from Europe PMC REST
(`www.ebi.ac.uk/europepmc/webservices/rest/{PMCID}/fullTextXML` and `.../supplementaryFiles`).
"Read" below means the text was opened. Formulas are copied from the text as closely as plain text
allows. Notation in square brackets is ours.

## Verdict for the stop rule

No source read here contains our result 2 (a bound that ties the K-value to Fisher information or to
estimator variance, with abundance and depth) or our result 3 (allocation of long reads across genes, or
capture-panel selection). The closest items are:

- miniQuant Supplementary Note 3: perturbation bounds of the form relative error <= K(A) x relative
  perturbation. No variance, no read count, no abundance.
- Zhang et al. 2026, supplement section "Impact of Different Transcript Expression Levels": it writes the
  multinomial covariance N p_j (1 - p_j) of region counts and says the error depends on expression, then
  studies it by simulation only. It gives no bound that combines the condition number with depth or
  abundance.
- IQSeq: Fisher information for several read types, added across technologies, per gene. No link to a
  condition number, no allocation across genes.

So the work goes on.

## 1. miniQuant (Li et al., Nat Biotechnol 2025; PMID 40461779; PMC12346831)

Opened: main text (XML) and Supplementary Information `41587_2025_2633_MOESM1_ESM.pdf`, Supplementary
Notes 1, 2, 3, 9 and 12. Notes 4, 10 and 13 (community model and EM) were skimmed only.

### Parameter and matrix (Supplementary Note 1)

- T isoforms, relative abundances theta = (theta_1, ..., theta_T)^T.
- Short reads, single length L, uniform start. Probability that a read comes from isoform t:
  `phi_t = P(R_n in t) = theta_t l~_t / sum_{u=1}^T theta_u l~_u`, with `l~_t = l_t - L + 1` the
  effective length. [So miniQuant's short-read parameter phi is the fraction of read start positions
  (nucleotide fraction), not the molecule fraction theta.]
- Regions (Note 2): the gene is cut into fragments at all exon-exon junction points and all isoform
  start and end points. Read start sites that align to the same combination of fragments form a region.
  `r~_s` is the number of start sites of region s.
- Matrix (Note 1, Section 1.2): `A = (A_st) in R^{S x T}`, `A_st = P(R_n in s | R_n in t) = (r~_s / l~_t) * 1{s in t}`.
  Region read proportions `b = (b_1, ..., b_S)^T` with `E[b_s] = sum_t (r~_s / l~_t) 1{s in t} phi_t` (Eq. S7).
  The linear system is `b = A phi` (Eq. S10); the estimate is the least squares solution of Eq. S9.
- Region counts follow a multinomial with probabilities `p_s = sum_t (r~_s / l~_t) 1{s in t} phi_t`
  (Eq. S3). Poisson (S4) and normal (S5) approximations are listed. The error analysis uses the normal
  model with equal variance tau^2 for every region (S5). [This equal-variance assumption is the point
  where abundance and depth drop out of their analysis. The multinomial variance of b_s is p_s(1-p_s)/N.]
- Remark S4: for long reads, the probability of isoform t is theta_t (no fragmentation), and A has a
  different form because long-read lengths are isoform specific.
- Remark S2: equivalence-class counts are sufficient statistics for phi.

### K-value (main text, Methods "K-value (generalized condition number)")

`K(A) = sigma_max / sigma_r`, where sigma_max and sigma_r are the largest and the smallest positive singular
values of A. Computed with 150 bp read length on filtered GENCODE. Note 2: genes whose isoforms are all
<= 150 bp have K = NA (698 genes in GENCODE v39). Of 29,257 genes with K = 1, 99.91% have one isoform.
27 multi-isoform genes have K = 1: 19 because only one isoform is longer than 150 bp; 2 because A is an
identity matrix; 6 because two isoforms differ by one base, which gives identical columns.
[The 6 identical-column genes are unidentifiable from short reads but have the smallest possible K. This
supports our statement S3.4 that K ignores unidentifiable directions.]

### Theorems (Supplementary Note 3)

Full column rank A (rank T):

- Theorem S1 (Eq. S11). b perturbed to b + delta b:
  `||delta phi||_2 / ||phi||_2 <= sec(rho) * K(A) * ||delta b||_2 / ||b||_2`, with `sec(rho) = ||b||_2 / ||A phi||_2`.
  Proof uses `A^+ = (A^T A)^{-1} A^T` and `||A^+||_2 ||A||_2 = K(A)`.
- Theorem S2 (Eq. S15). `delta phi = sum_{i=1}^T (u_i^T delta b / sigma_i) v_i` from the SVD `A = U Sigma V^T`.
  Remark S5: errors are driven by the smallest singular value and its right singular vector v_T.
- Theorem S3 (Eq. S20). A perturbed to A + delta A, when `K(A) ||delta A||_2 / ||A||_2 < 1`:
  `||delta phi||_2/||phi||_2 <= K(A) / (1 - K(A) ||delta A||_2/||A||_2) * (tan(rho) + ||delta A||_2/||A||_2)`.
- Theorem S4: both A and b perturbed (same form with an added sec(rho) ||delta b||/||b|| term).

Rank-deficient A (rank r < T):

- Theorem S5 (Eq. S28): a bound of the same type with an extra `K(A) ||delta A||_2/||A||_2` term, from
  "Theorem 2.1 in ref 16". [Here phi denotes the least squares solution of the rank-deficient system. As
  we read it, this bounds the change of that solution under perturbation. It does not bound the
  distance to the true phi along ker(A), which no short-read estimator can recover.]
- Remark S6 summary: relative error <~ K(A) * (relative perturbation of b and/or A).

### What miniQuant says about K and design

- Main text: "Because sampling error depends on sequencing depth and gene isoform abundance, and
  deconvolution error depends on the complexity of read-isoform alignments (that is, K-value), a
  sophisticated integration should be gene- and data-specific." miniQuant-H learns a long-read weight per
  gene community.
- Main text: "sorting genes with K-values can guide the selection of reliable targets for rigorous
  downstream analysis at the gene isoform level." [This is about which genes to trust, not about which
  genes to sequence with long reads. miniQuant does not propose K for panel design.]
- Supplementary Note 9: long reads are split into full splice match (FSM) and fragmental match reads;
  cDNA-ONT has the lowest FSM share. [This supports a truncation-aware long-read class model.]

## 2. Zhang, Guo, Liu, Zou, Brief Bioinform 2026 (PMID 41894166; PMC13023374)

Opened: main text (XML) and `supplementary_materials_v20_bbag134.pdf`. Limit: the formulas in the main
text are images that the XML links but that the allowed hosts do not serve. Statements below are taken
from the words of the main text and from the supplement PDF, which has its formulas as text.

- Matrix: a "gene-specific random matrix" c built from transcript regions and read length; each element
  is a weighted count of read start positions divided by `L(T_j) - L(r) + 1` (supplement, Step 5).
  Each column of c sums to 1 (supplement, "Fundamental Properties", item 2). [Same structure as
  miniQuant's A.]
- Condition number: the supplement analyses `kappa(c^T c)`. [For a full-rank c this is K(c)^2.]
- Proposition 1: if the random matrix is full rank, the MLE of transcript quantification is unique;
  otherwise it is not. The supplement shows that `omega + epsilon h`, h in ker(c), stays optimal while
  it stays nonnegative, using `1^T c h = 0`.
- Proposition 2: for sufficiently long reads the condition number is close to 1 (Cauchy-Schwarz and
  Gershgorin argument).
- Proposition 3: "The CN of hybrid-seq is no greater than the maximum of the CN of the two individual
  sequencing methods." Proof by Weyl's inequality. The mixing ratio of short reads is found by grid
  search; the text states sequencing depth is held constant in that experiment.
- Supplement, "Impact of Different Transcript Expression Levels" (Eqs. 10-14): region counts are
  multinomial with `Cov(n) ~ diag(N p_j (1 - p_j))` (components assumed independent); the effect of
  expression is then studied by adding normal noise in simulation. No closed-form variance bound.

No Fisher information, no budget, no cost, no allocation across genes, no targeted design.

## 3. IQSeq (Du et al., PLoS One 2012; PMID 22238592; PMC3253133)

Opened: main text (XML), equation images from the supplementary zip, and Text S1 (`pone.0029175.s001.pdf`).

- Likelihood (Eq. 2 of the main text): `Theta^ = argmax_Theta sum_{m=1}^M sum_{s in s_{m,*}} log sum_{k=1}^K delta_{s,k} theta_k G^{(m)}_{s,k}`,
  where m indexes sampling methods (read technologies), k isoforms, `delta_{s,k}` indicates that partial
  sample s is compatible with isoform k, and `G^{(m)}_{s,k}` is the probability that method m produces s
  from isoform k.
- Observed Fisher information (Eqs. 9-10), free parameters theta_1..theta_{K-1}:
  `I(Theta)_{p,q} = sum_m sum_s (delta_{s,p} G_{s,p} - delta_{s,K} G_{s,K})(delta_{s,q} G_{s,q} - delta_{s,K} G_{s,K}) / [sum_k delta_{s,k} theta_k G_{s,k}]^2`.
- Expected Fisher information (Eq. 11) is its expectation.
- Covariance approximation (Eq. 13): the (K-1)x(K-1) block is I^{-1}; the last row and column follow from
  the sum constraint.
- Heuristic (Eq. 14): `Average(var(theta^_k)) ~ (sum_{k=1}^{K-1} 1 / I(Theta)_{k,k}) / (K - 1)`.
  [Note: this uses the reciprocal of the diagonal of I, not the diagonal of I^{-1}. It ignores
  correlation between isoforms, which is exactly the effect that the K-value measures.]
- Additivity across technologies (Eq. 16): `I(Theta)_{p,q} = sum_{m=1}^M N_m I^{(m)}(Theta)_{p,q}`, with
  `I^{(m)}` the expected information of one partial sample of method m (Eq. 17).
- Results: cost-mix curves for single genes, for a fixed total cost split between technologies
  (Figure 4 and text). One gene at a time; no choice among genes.

## 4. Other sources (abstract level, from PubMed metadata)

| PMID | Paper | Relevance to the theory |
| --- | --- | --- |
| 21057496 | Katz et al., Nat Methods 2010 (MISO) | Bayesian isoform model with confidence intervals and RNA-seq design guidelines. Background for Bayesian posterior variance. Abstract only. |
| 43010880 | Chervontseva et al., Nucleic Acids Res 2026 | Depth guidelines for alternative splicing; depth used in cohorts is often not enough. Context for depth dependence. Abstract only. |
| 23846746 | LeGault and Dewey, Bioinformatics 2013 | Probabilistic splice graphs; proves the models are often identifiable. Background for the non-identifiable case. Abstract only. |
| 38849569 | Pardo-Palacios et al., Nat Methods 2024 (LRGASP) | Greater long-read depth improved quantification accuracy. Context. Abstract only. |
| 27502218 | Hardwick et al., Nat Methods 2016 (sequins) | Spike-in truth for the SG-NEx experiment. Not used by the theory. |
| 40662837 | Zare Jousheghani et al., Bioinformatics 2025 (oarfish) | Long-read quantification with a coverage score in the assignment probability. Supports a class model with truncation. Abstract only. |
| 41325434 | Loving et al., PLoS Comput Biol 2025 (lr-kallisto) | Long-read quantification improved by exome capture. Context for capture panels. Abstract only. |
| 28263959 | Patro et al., Nat Methods 2017 (Salmon) | Equivalence-class quantifier. Background. Abstract only. |

## 5. Background mathematics used in the proofs

Checked against Crossref on 2026-12-10.

- van der Vaart AW. Asymptotic Statistics. Cambridge University Press, 1998. doi:10.1017/CBO9780511802256.
  Used only for the Bernstein-von Mises theorem in statement S2.6 (cited, not reproved).
- Gill RD, Levit BY. Applications of the van Trees inequality: a Bayesian Cramer-Rao bound. Bernoulli
  1995. doi:10.2307/3318681. Statement S2.4 gives its own proof of the matrix form it needs, so the
  citation is for credit only.

All other tools (Sherman-Morrison, Courant-Fischer, Loewner order facts, KKT) are proved in place or are
textbook linear algebra.

## 6. Stopping rule: sources checked on 2026-12-10

Checked while the stopping rule was derived. "Opened" says how much was read.

| Source | Identifier (checked) | Opened | What it gives | What it does not give |
| --- | --- | --- | --- | --- |
| Weilguny et al., Nat Biotechnol 2023 (BOSS-RUNS) | PMID 36593407, PMC10344778, doi:10.1038/s41587-022-01580-z (Europe PMC record) | Main text and Methods (Europe PMC full-text XML); Supplementary Methods not opened | Accept/reject strategy for nanopore adaptive sampling that maximises expected benefit per unit time, `S^ = argmax_S U_S / t_S` (Methods Eq. 6); time model with acquisition alpha, decision prefix mu, rejection rho (defaults rho = alpha = 300 bases); `t_S = alpha + mu + rho + abs(S)/(2N) (lambda - mu - rho)`, so every accepted read has the same expected extra time; strategy built by ranking positions by benefit `U - S^mu` and adding while the rate improves; benefit is a Bayesian genotype-uncertainty score per position | No stopping rule (only "time-to-answer" in the abstract), no isoform model, no capture panels, no regret bound |
| Howard, IEEE Trans Syst Sci Cybern 1966, "Information value theory" | doi:10.1109/TSSC.1966.300074 (Crossref) | Crossref record only | Credit for the value-of-information idea | Not used in any proof |
| Frazier, Powell, Dayanik, SIAM J Control Optim 2008, knowledge-gradient policy | doi:10.1137/070693424 (Crossref, abstract read) | Crossref abstract | One-step-lookahead value-of-information policy; optimal for one period and in the infinite-horizon limit in their normal ranking-and-selection model | Not used in any proof; different model |
| Dinkelbach, Management Science 1967, "On nonlinear fractional programming" | doi:10.1287/mnsc.13.7.492 (Crossref, abstract read) | Crossref abstract | Parametric method for ratio objectives (credit for S5.8) | S5.8 is proved in place |
| Chow and Robbins, Z Wahrscheinlichkeitstheorie 1963, "On optimal stopping rules" | doi:10.1007/BF00535296 (Crossref) | Crossref record only | Credit for the monotone case | S5.7(b) is proved in place (finite horizon) |
| Lapka, Poniatowska-Rynkiewicz, Zmienko, Funct Integr Genomics 2026, adaptive sampling review | PMID 43052478, doi:10.1007/s10142-026-02134-1 | Abstract (Europe PMC) | Review of adaptive sampling, including transcriptome use | No stopping rule or value-of-information criterion in the abstract |

Europe PMC searches on 2026-12-10 for `"stopping rule" AND (nanopore OR "long-read") AND (isoform OR transcript)`,
`"adaptive sampling" AND isoform AND (Bayesian OR "information gain")` and `"sequencing depth" AND "optimal stopping"`
returned no paper with a stopping rule for isoform quantification (top hits by title only).

Verdict for result 4: no source read gives a stopping rule for isoform quantification, a regret bound for a
plug-in stopping rule in the Fisher form, or a comparison of run-level and gene-level stopping under capture.
