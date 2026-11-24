# Referee Report: 'When Do Random Effects Models Reduce to Fixed-Effect Alternatives?'
*2026-11-17 17:13 PST*

Manuscript: `analysis/report/report.Rmd` (workspace
`18-mmrm-vs-lm-simple/mmrmlm`). Target venue assumed: *Statistics in
Medicine* (tutorial or teaching-note track), given the CSL file and
the applied orientation.

## 1. Summary of the manuscript

The manuscript asks when a random-effects or joint (marginal) model
for a two-group longitudinal trial reduces to a simpler fixed-effect
analysis. Two settings are studied by argument and Monte Carlo
simulation (2000 replications per scenario, $n = 30$ per arm). In
Setting 1 (pre-post, complete data) a baseline-constrained,
unstructured-covariance `gls` MMRM is compared with ANCOVA on baseline
over a $3 \times 3$ grid of correlation and variance ratio; the paper
claims the point estimates are algebraically identical (Appendix A)
and the SEs asymptotically equivalent. In Setting 2 (three equally
spaced visits, slope-only random effect, no random intercept) a
per-subject mean-change summary statistic is compared with a
random-slopes `lme`; the paper reports the SE ratio stays within 0.5%
of 1 over $\sigma_b/\sigma \in \{0.125, 0.5, 2\}$ and describes this as
a design-specific empirical finding. A third setting (cLDA versus
longitudinal ANCOVA) is discussed from the literature only. The paper
disclaims new theory and positions itself as an accessible,
simulation-verified synthesis.

## 2. Overall assessment and recommendation

**Recommendation: major revision** (for a tutorial/teaching venue;
reject in its present form for a methods-research venue such as JASA,
JRSS-B, or Biometrika, where there is no new theory).

The simulation infrastructure is sound in several respects: a single
pinned RNG stream, precomputed `.rds` output, MCSEs per Morris et al.,
inline headline numbers, and an honest non-convergence count. The
synthesis aim is reasonable. However, the paper's two central
statements are each mis-characterized in a way that a referee can
verify directly. (a) The Appendix A proof of exact point-estimate
identity in Setting 1 rests on a false step, and the identity in fact
holds for ML but not for REML, which is what `gls` fits by default.
(b) The Setting 2 'finding' is not an empirical, design-specific
phenomenon but an exact algebraic identity for point estimates
(GLS equals OLS when the random-effects design lies in the column space
of the fixed-effects design and the data are balanced and complete),
so the simulation cannot, in principle, exhibit the divergence it is
framed as searching for. In addition, the Results text attributes a
systematic Setting 1 SE difference to Monte Carlo error, and large
portions of the manuscript narrate the history of earlier drafts,
which does not belong in a submitted paper.

## 3. Significance and novelty

All results in the paper are known. The two-timepoint
cLDA/ANCOVA/MMRM relationships are treated in Liu et al. (2009), Lu
(2010), Yang and Tsiatis (2001), Crager (1987), and Senn (2006). The
balanced-data equality of GLS and OLS fixed-effect estimators, and
hence of summary-statistic slope analyses and random-slopes LMMs, is a
textbook consequence of Zyskind's (1967) condition and is discussed in
Laird and Ware (1982), Frison and Pocock (1992, 1997), and Verbeke and
Molenberghs (2000). The stated contribution is therefore expository.
That can be a legitimate contribution for a tutorial venue (*Statistics
in Medicine* tutorial track, *The American Statistician* teaching
corner, *Pharmaceutical Statistics*), but only if the exposition is
correct and explains *why* the equivalences hold. At present the paper
treats both equivalences as phenomena to be detected by simulation,
which is weaker than the available closed-form explanation.

Contemporariness: the paper does not engage with current MMRM
software practice (the `mmrm` R package with Kenward-Roger and
Satterthwaite adjustments; Sabanés Bové et al.), the FDA 2023
covariate-adjustment guidance, or the estimands framework (ICH E9(R1)),
all of which a current referee in this area would expect to see at
least acknowledged. Schuler (2021) and Wang et al. (2024) are relevant
recent comparisons of MMRM and ANCOVA under misspecification.

## 4. Major comments

**M1. Appendix A, 'Identity (baseline-constrained case)', and Methods
'Algebraic equivalence': the proof is incorrect, and the claimed
exact identity holds for ML, not REML.**
*Status: verified (executed) and inspected.*
The appendix asserts that `gls` estimates $\hat\sigma_{12}$ and
$\hat\sigma_1^2$ from residuals about the *shared* baseline mean and
that these are 'numerically the same pooled sums of squares' that
define $S_{12}, S_{11}$ in ANCOVA. But $S_{11}$ is defined (Appendix A,
first paragraph) as the *within-group* baseline variance, i.e. about
group-specific baseline means. These are different quantities whenever
baseline means differ by group, so the stated step is false. I
computed the closed form with shared-baseline residual moments on a
dataset with deliberate baseline imbalance: it gave 0.811 versus
ANCOVA 0.786. The correct argument is a likelihood factorization:
$f(y_0, y_1) = f(y_0; \eta_0, \sigma_1^2)\, f(y_1 \mid y_0; \alpha +
\gamma g + \phi y_0, \sigma_\epsilon^2)$, with the constrained-model
parameters a bijection onto variation-independent blocks, so the ML
estimate of $\gamma$ equals the ANCOVA OLS coefficient exactly. REML
does not factor in the same way. Running the paper's own `gls`
specification with tolerances tightened to $10^{-12}$ on that dataset
gave ANCOVA $-$ gls differences of $3.4 \times 10^{-5}$ under REML
and $3.4 \times 10^{-7}$ under ML. Over 200 random datasets at
$\rho = 0.6$, REML differences reached $7 \times 10^{-5}$. In the
shipped `.rds`, per-replication differences reach $1.1 \times
10^{-4}$. The appendix attributes these to 'optimizer tolerance'; the
evidence indicates they are a REML-versus-ML effect.
*Why it matters:* the paper's headline claim ('algebraically
identical', abstract and Condition 1) is true only for the ML fit,
and the proof offered would not survive review.
*Remedy:* replace Appendix A with the factorization argument; state
that the identity is exact under ML and holds to $O(n^{-1})$ under
REML; either fit `method = "ML"` in `sim_prepost()` to exhibit the
exact identity, or report both. Also note that the Methods text says
'for balanced groups' while the appendix says 'balanced or
unbalanced'; the factorization argument does not need balance, so
make these consistent.

**M2. Setting 2 is an algebraic identity, not a design-specific
empirical finding.**
*Status: verified (executed) and inspected.*
With $t = (0, 1, 2)$, the per-subject mean of consecutive differences
is $(y_{i3} - y_{i1})/2$, which equals the per-subject OLS slope. The
random-effects design $Z_i = t$ lies in the column space of the
per-subject fixed-effects design, and all subjects share the same
design with complete data. Under these conditions GLS equals OLS for
any $(\sigma_b, \sigma)$ (Zyskind's condition), and the pooled OLS
group-by-time coefficient equals the difference in mean per-subject
slopes. The shipped `.rds` confirms this: the two point estimates
agree to $\leq 2.6 \times 10^{-14}$ in every replication of every
scenario. The residual SE ratio (0.994 to 1.000) reflects only how the
common variance $\sigma_b^2 + \sigma^2/2$ is estimated (OLS on 58 df
versus REML variance components), not efficiency.
*Why it matters:* Results, Headline findings, Discussion Condition 2,
and the abstract present the absence of divergence as something
learned from simulation, and frame it against a Frost-Kenward-Fox
prediction of growing efficiency gain with $\sigma_b/\sigma$. In this
design no efficiency gain is possible at any $\sigma_b/\sigma$, so the
simulation grid answers a question whose answer is known a priori. The
Introduction's statement that the ratio 'governs the degree of
equivalence' in this setting is therefore incorrect.
*Remedy:* state and prove the identity (two lines); keep the
simulation only to illustrate SE and coverage behavior; and, if the
paper wants a setting in which the ratio matters, simulate one where
the identity fails (unequal spacing, subject-specific visit times,
monotone dropout, or a summary statistic that is not the OLS slope).

**M3. Results, Setting 1: the systematic SE difference is attributed
to Monte Carlo error.**
*Status: verified (recomputed from shipped `.rds`).*
The text says the 'maximum discrepancy in any metric is attributable
to Monte Carlo error'. In every one of the nine scenarios the MMRM
mean SE is about 1.8% smaller than the ANCOVA mean SE (for example
2.430 versus 2.472 at $\rho = 0.3$, ratio 1); MMRM coverage is
uniformly lower (for example 0.9390 versus 0.9435) and power uniformly
higher. A same-direction difference in nine of nine paired comparisons
is not Monte Carlo noise. The direction is what one expects from a
REML marginal SE with no degrees-of-freedom correction versus an OLS
SE on $n - 3$ df.
*Remedy:* report the paired SE ratio with its MCSE, describe the gap
as systematic, explain its source, and connect it to the
Kenward-Roger remark in Limitations. The Methods text already concedes
the SEs differ; the Results paragraph contradicts it.

**M4. Manuscript narrates its own revision history.**
*Status: inspected.*
Extended passages describe earlier drafts: the 'cell-means'
specification (Methods, two subsections), the 'earlier,
non-reproducible version' (abstract), the withdrawn thresholds '4, 2,
and 0.25' (Results Setting 2 and Discussion Condition 2), the Table 2
caption ('Power and coverage were absent from earlier versions of this
table'), and the superseded 'ADEMP Compliance' section in
Reproducibility. A reader of a submitted paper has no access to these
drafts and no use for the history.
*Remedy:* remove all draft-history material. Retain, if desired, a
short, forward-looking remark that the cell-means contrast is a
common specification error, with the one-line reason (saturated mean
model gives the unadjusted difference).

**M5. Inference reference distribution and small-sample correction.**
*Status: inspected.*
Both settings use Wald $z$ intervals for all methods. This places
ANCOVA, which has an exact $t_{n-3}$ reference, on an artificially
weakened footing and hides the practically relevant comparison
(ANCOVA $t$ versus MMRM with Kenward-Roger). Coverage near 0.94 for
MMRM at $n = 30$ per arm is the expected consequence. The paper's
practical advice ('inference from either is adequate') is not
supported for the small-sample regime it claims to address.
*Remedy:* add the $t$-reference ANCOVA and a Kenward-Roger or
Satterthwaite MMRM (the `mmrm` package provides both), and include at
least one smaller $n$ (for example 10 or 15 per arm) where the
difference matters.

**M6. Discussion paragraph 'the random effects are not contributing
additional information ... merely a different parameterization'.**
*Status: inspected.*
In Setting 1 there are no random effects (the Methods terminological
note says so explicitly), so this sentence contradicts the paper's own
framing. The title and the abstract also frame the paper around
'random effects models', while one of the two implemented settings
involves none. *Remedy:* reframe the title and Discussion as 'joint
(marginal) versus conditional' for Setting 1, and reserve
'random effects' for Setting 2.

## 5. Minor comments

1. Methods, 'Algebraic equivalence', displayed equation: the notation
   $(\bar{Y}_{1\cdot1} - \bar{Y}_{1\cdot0}) - \hat r(\bar{Y}_{0\cdot1}
   - \bar{Y}_{0\cdot0})$ with $\bar Y_{g\cdot j}$ (group first) reads
   as within-group change, which is not the estimator. Appendix A uses
   $\bar Y_{11} - \bar Y_{01}$ with the opposite index meaning. Use one
   convention.
2. Methods, 'Point-estimate identity': 'GLS ... is equivalent to two
   separate OLS fits, one per group ... with a common slope constrained
   across groups' is self-contradictory (separate fits cannot share a
   slope). Rephrase as a single pooled within-group regression.
3. Discussion, paragraph after Condition 3: 'time-by-covariance
   interactions' should be 'time-by-covariate interactions'
   (Sullivan et al. 2022).
4. Discussion: Condition 3 cites 'Liang and Zeger 2000; Liu et al.
   2009; Lu et al. 2010' as plain text instead of cite keys, and Lu
   (2010) is single-authored, so 'Lu et al.' is wrong.
5. Future research item 2: 'The exact equivalence ... does not hold
   with three or more visits unless the covariance is unstructured' is
   asserted without argument or reference; with complete data and
   unstructured covariance the factorization of M1 extends, but this
   should be stated precisely.
6. Future research item 5 uses '---' (rendered as em dashes).
7. Setting 2, Table 2: at $\sigma_b = 8$ the mean estimate is 1.907
   against a true 2 (about 1.9 MCSE). Probably Monte Carlo noise, but
   comment on it since the table invites the reader to check bias.
8. Methods, ADEMP 'Performance measures': the $n_{\text{sims}}$
   justification ('coverage MCSE $\le 0.5$ pp at 0.95 requires
   $n_{\text{sims}} \ge 1{,}900$') is correct; good. State that the
   SE-ratio comparison, which is the quantity of interest, is paired
   and has a much smaller MCSE than the unpaired MCSEs tabulated.
9. Setting 2 Methods: '$t = 0, t, 2t$' overloads $t$; use
   $t_j = 0, \delta, 2\delta$.
10. Figure 2 (SE comparison, nine facets with `scales = "free"`):
    free scales visually hide the systematic 1.8% offset described in
    M3. Plot the SE ratio instead.
11. Keywords appear inside the Introduction; move to the front matter.
12. Two-timepoint label: the Setting 1 simulation uses
    `varIdent(form = ~ 1 | time_num)`, with `time_num` numeric; it
    works, but `time_f` would be clearer.
13. Brogan and Kutner (1980): the statement that the difference-score
    analysis 'requires fewer assumptions' than repeated-measures ANOVA
    is plausible but should be stated more carefully (it requires
    fewer *covariance* assumptions; it does not adjust for baseline).

## 6. Missing and questionable references

| Claim location | Issue | Suggested source |
|---|---|---|
| Appendix A; Condition 1 | Correct proof via likelihood factorization; equivalence of ANCOVA and constrained model | Crager MR. Analysis of covariance in parallel-group clinical trials with pretreatment baselines. *Biometrics* 1987;43:895-901. |
| Introduction, Foundational results | Efficiency comparison of t test, change score, ANCOVA, GEE in pre-post trials is the most directly relevant prior study and is absent | Yang L, Tsiatis AA. Efficiency study of estimators for a treatment effect in a pretest-posttest trial. *The American Statistician* 2001;55:314-321. |
| Setting 2; Condition 2 | GLS = OLS identity that explains the Setting 2 result | Zyskind G. On canonical forms, non-negative covariance matrices and best and simple least squares linear estimators in linear models. *Ann Math Stat* 1967;38:1092-1109. |
| Modern MMRM practice | Current software with Kenward-Roger/Satterthwaite | Sabanés Bové D, et al. mmrm: Mixed Models for Repeated Measures. R package (CRAN). |
| Modern MMRM practice | Recent MMRM-vs-ANCOVA comparison under misspecification | Schuler A. Mixed models for repeated measures should include time-by-covariate interactions to assure power gains... (arXiv 2108.06621, 2021); verify relation to Sullivan et al. 2022. |
| Introduction | Estimands framing now expected for any MMRM discussion | ICH E9(R1) Addendum on estimands and sensitivity analysis, 2019. |
| Frost-Kenward-Fox paragraph | 'their equation 8', 'equation 6', 'Section 2.2' and the conditions $\sigma_{12} < \sigma_1^2$, $\sigma_1^2 = \sigma_2^2$ | Not verified against the paper by this reviewer; the authors should confirm equation numbers and conditions, since the paper's own simulation varies $\sigma_2/\sigma_1$ and finds identity regardless, contradicting the stated $\sigma_1^2 = \sigma_2^2$ requirement. |
| Condition 3 | '1-4% additional power' attributed to Lu (2010) | Not verified; give the table or section. |
| Introduction, summary statistics | Senn et al. (2000) 'special cases of the general mixed model when within-subject covariance is compound symmetric' | Plausible; not verified. |

Bibliography hygiene: entries are complete with DOIs except
Liang and Zeger (2000), which lacks a DOI/URL (acceptable for
*Sankhyā*). `mallinckrodt2008recommendations` uses 'and others';
list authors as the journal requires.

## 7. Suggestions for strengthening the paper

1. Make the paper explain the equivalences rather than detect them:
   one short theorem per setting (likelihood factorization; Zyskind
   condition), then simulations that probe where each breaks.
2. Add settings where the equivalences fail: missing follow-up under
   MAR (Setting 1, where MMRM uses incomplete cases and ANCOVA cannot),
   unequal visit spacing or subject-specific times (Setting 2), and
   unbalanced allocation.
3. Implement cLDA (Setting 3), or drop it from the framing; at present
   the 'three conditions' structure promises more than the paper
   delivers.
4. Report paired MCSEs for the between-method differences, which are
   the estimands of interest.
5. Replace `nlme::gls` with the `mmrm` package for the MMRM arm to
   match current practice and obtain KR/Satterthwaite df.

## 8. Scope of this review

- **Verified (executed):** (i) ANCOVA versus baseline-constrained
  `gls` under REML and ML with tight tolerances on one imbalanced
  dataset, and over 200 random datasets; (ii) Setting 2 point-estimate
  identity on 50 fresh datasets and on all 6000 shipped replications;
  (iii) Setting 1 per-scenario mean SE, coverage, and power recomputed
  from the shipped `sim_results_prepost.rds`; (iv) per-replication
  ANCOVA-MMRM differences in the shipped output.
- **Inspected:** full `report.Rmd`, `R/sim_kernels.R`,
  `references.bib`; consistency of prose, equations, and code
  (sample sizes, $\gamma$, $\sigma$, seeds, reference distribution).
- **Not checked:** the render (not run); `run_simulations.R` and the
  tinytest file were not executed; claims about the content of Frost
  et al. (2008), Lu (2010), Senn et al. (2000), and Brogan and Kutner
  (1980) were not checked against the source papers.
- **Literature searches run:** 'constrained longitudinal data analysis
  ANCOVA maximum likelihood identical complete data REML'; 'mmrm R
  package Kenward-Roger'; 'Yang Tsiatis 2001 efficiency pretest-posttest'.
  Crager (1987) and Zyskind (1967) are cited from the reviewer's
  knowledge and should be checked for exact pagination.
