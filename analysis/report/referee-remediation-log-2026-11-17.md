# Referee Remediation Log: report.Rmd
*2026-11-17 18:04 PST*

Input: `referee-report-2026-11-17.md` (same directory). Changes build
on the uncommitted voice revision (`voice-revision-log-2026-11-17.md`)
and are in the working tree only. Nothing was staged, committed, or
pushed. The shipped Setting 1 and Setting 2 `.rds` files were not
regenerated; every new Setting 1 and 2 number is computed from them
by inline R.

Tier mapping used: Major comments M1 to M6 = correctness/Major;
Minor comments 1 to 13 and the Missing references table = acceptance;
Suggestions 1 to 5 = polish.

## 1. Fixed

### Major comments

- **M1 (Appendix A proof; ML versus REML)** `[verified]`. Appendix A
  is rewritten around the likelihood factorization
  $f(y_0)f(y_1 \mid y_0)$. The false step (shared-baseline residual
  moments equal the within-group $S_{11}$, $S_{12}$) is removed. The
  Methods 'Algebraic equivalence' text and Discussion Condition 1
  follow suit, and the 'balanced groups' versus 'balanced or
  unbalanced' inconsistency is gone (the proof needs neither).
  **Disagreement with the referee, with evidence:** the identity is
  exact under REML as well as ML. The REML adjustment
  $\log\det(X'V^{-1}X)$ does not depend on the regression slope
  $\phi$ after a unit-Jacobian change of mean parameters, so REML and
  ML both return the ANCOVA slope. Direct high-precision maximization
  of both criteria on an imbalanced data set gave
  $\hat\phi - \hat\phi_{\mathrm{ANCOVA}} = 2.2\times10^{-9}$ (REML) and
  $6.9\times10^{-9}$ (ML), with gamma differences $8.8\times10^{-10}$
  and $2.8\times10^{-9}$. `gls` at tolerance $10^{-12}$ gave
  $4.7\times10^{-8}$ (REML) and $3.1\times10^{-9}$ (ML); `mmrm` gave
  about $10^{-6}$ for both. On other seeds, `gls` stopped short of
  $10^{-6}$ under both criteria, or failed outright. The referee's
  REML-only gaps are therefore `gls` optimizer behavior, not a REML
  effect. A fit with `method = "ML"` was not added to `sim_prepost()`
  because it would show nothing that REML does not. The appendix now
  also gives closed forms for both SEs (verified against `lm`/`gls`
  to seven significant digits) and a short cell-means remark.
- **M2 (Setting 2 is an algebraic identity)** `[verified]`. Methods
  'Setting 2' now states and proves the identity (equal spacing makes
  the mean change the per-subject OLS slope; $VX = XM$, so GLS = OLS
  by Zyskind's condition). Verified on the shipped output (largest
  per-replication gap $2.6\times10^{-14}$) and on 10 fresh data sets
  *with* a random intercept and unequal group sizes (gaps below
  $10^{-14}$). Every 'ratio governs equivalence' or 'design-specific
  finding' statement was removed or rewritten: abstract, Present
  study item 2, Methods Setting 2, Results Setting 2, Headline
  findings, Discussion Condition 2, Limitations. The hard-coded SE
  ratios 0.994/0.997/1.000 are now inline R (paired ratios with MCSE).
  The simulation is described as illustrating SEs, coverage, and power
  only.
- **M3 (systematic SE gap attributed to Monte Carlo error)**
  `[verified]`. New chunk `paired-prepost` computes the per-replication
  SE ratio. Mean paired ratio is 0.983 in all nine scenarios, MCSE at
  most 0.0003, matching the closed-form prediction
  $\{(n-3)/(n-2)\}^{1/2}\{1+1/(n-4)\}^{-1/2} = 0.983$. The Results
  paragraph now calls the gap systematic, names its two sources
  (omitted $d_0^2/S_{11}$ term; $n-2$ versus $n-3$ divisor), and
  reports that MMRM coverage is lower in all nine scenarios (count
  computed inline).
- **M4 (revision history in the manuscript)** `[applied, verified by
  grep]`. Removed: abstract 'earlier, non-reproducible version'
  sentence; Methods cell-means paragraph and the 'An earlier draft
  ... $\mathbf L = (0,0,-1,1)'$' block with its equation; Setting 2
  'An earlier version ... corrected here'; the Results thresholds
  paragraph (4, 2, 0.25); Discussion 'An earlier version' paragraph;
  Table 2 caption history sentence; Reproducibility 'supersedes an
  earlier ADEMP Compliance section'. A one-paragraph forward-looking
  cell-means warning is kept (Methods and Appendix A). `grep -i
  'earlier|previous|draft|withdrawn|supersed|corrected here'` returns
  nothing in the manuscript body.
- **M5 (z reference; no small-sample correction)** `[verified]`. New
  kernel `sim_prepost_inference()` (R/sim_kernels.R) and an add-on
  block in `analysis/scripts/run_simulations.R` with its own seed
  (20261117), so the shipped stream is untouched. It compares ANCOVA
  z, ANCOVA $t_{n-3}$, `gls` z, and `mmrm` Kenward-Roger at
  $n \in \{10, 15, 30\}$ per arm (2000 replications each), output
  `analysis/data/derived_data/sim_results_prepost_smalln.rds`. New
  Table 3 and Results subsection 'Small-sample inference'; Discussion
  Condition 1 practical advice rewritten from those results.
  Results (2000 replications per arm size; coverage MCSE at most
  0.006): at 10 per arm, coverage is 0.946 for ANCOVA $t$, 0.928
  for ANCOVA $z$, 0.914 for `gls` $z$, and 0.932 for `mmrm` KR; at
  30 per arm the four are 0.947, 0.941, 0.938, 0.943. The KR SE
  equals the `gls` SE (0.943 times the ANCOVA SE at 10 per arm) and
  its df are about $n - 2$, so KR only partly repairs coverage. The
  manuscript says this, with the hedged reading that KR does not
  restore the omitted baseline-imbalance term. The practical advice
  now favors ANCOVA with its $t$ reference. Wall time was 31 minutes
  because the host was heavily loaded (load average about 350); CPU
  time was about 4 minutes. No `mmrm` fits failed. The referee's
  'inference from either is adequate' sentence is gone.
- **M6 ('random effects' framing of Setting 1)** `[applied]`. The
  Discussion paragraph claiming 'the random effects are not
  contributing ... different parameterization' is rewritten as joint
  versus conditional parameterizations of one likelihood; random
  effects are mentioned only for Setting 2. Present study item 1 says
  Setting 1 has no random effects. **Title changed** to 'When Do
  Joint and Random-Effects Models Reduce to Fixed-Effect
  Alternatives? ...'. The author may wish to veto or reword this.

### Minor comments

- 1 `[applied]` Methods equation now uses $\bar Y_{gj}$ (group $g$,
  time $j$), the same convention as Appendix A, giving
  $(\bar Y_{11} - \bar Y_{01}) - \hat r(\bar Y_{10} - \bar Y_{00})$.
- 2 `[applied]` 'two separate OLS fits ... common slope' removed with
  the rewrite of the point-estimate paragraph.
- 3 `[applied]` 'time-by-covariance' removed (sentence rewritten with
  the Schuler correction below).
- 4 `[applied]` Condition 3 plain-text citations replaced by
  `@liang2000longitudinal; @liu2009baseline; @lu2010efficiency`.
- 5 `[verified]` Future research item 2 now states the precise
  conditions (complete data, unstructured covariance, saturated
  post-baseline mean) and the SUR argument; checked numerically on
  one three-visit data set (unstructured: gap $2\times10^{-6}$ REML;
  compound symmetry: gap 0.25).
- 6 `[verified]` No `---` remains in the body (the voice revision had
  already removed it).
- 7 `[applied]` New paragraph comments on the $\sigma_b = 8$ mean
  estimate (inline: 1.907, about 1.9 MCSE from 2).
- 8 `[applied]` ADEMP performance-measures bullet notes that the SE
  comparison is paired and has a much smaller MCSE.
- 9 `[applied]` Setting 2 visit times now $t_j = 0, \delta, 2\delta$,
  with $\delta = 1$ in the simulation.
- 10 `[applied]` Figure 2 now plots the paired SE ratio by scenario,
  with reference lines at 1 and the predicted 0.983.
- 11 `[applied]` Keywords moved from the Introduction into the YAML
  abstract block.
- 12 `[applied, partial]` The new kernel uses `varIdent(form = ~ 1 |
  time_f)`. `sim_prepost()` was left with `time_num` so that the code
  that produced the shipped `.rds` is unchanged; the two forms define
  the same strata.
- 13 `[applied]` Brogan and Kutner sentence now says the
  difference-score analysis makes fewer *covariance* assumptions and
  does not adjust for baseline.

### Missing and questionable references

- Zyskind (1967) added (`zyskind1967canonical`), cited for the
  Setting 2 identity. Verified via Crossref (Ann Math Stat 38(4):
  1092-1109, doi 10.1214/aoms/1177698779).
- Crager (1987) added (`crager1987analysis`), Biometrics 43(4):
  895-901, doi 10.2307/2531543 (Crossref; end page from a citing
  bibliography). Cited only for its topic (ANCOVA in parallel-group
  trials with baselines), **not** for the factorization argument,
  since its content could not be checked.
- Yang and Tsiatis (2001) added (`yang2001efficiency`), Am Stat
  55(4):314-321, verified via Crossref. Cited only as an efficiency
  study of estimators in this design.
- mmrm package added (`sabanesbove2026mmrm`, from
  `citation('mmrm')`, version 0.3.19) and ICH E9(R1) added
  (`ich2019e9r1`, Step 4 adopted 20 November 2019, verified by web
  search). One estimand sentence added to the Introduction.
- Schuler (2021/2022): see 'New issues' (it replaces a misattributed
  entry).
- Frost et al. conditions: the sentence claiming the identity
  'requires ... $\sigma_1^2 = \sigma_2^2$' was removed, since the
  proof and the simulation both show no such requirement. Equation
  numbers 6 and 8 were kept but remain unverified (see Deferred).
  '(Section 2.2)' was dropped from Condition 1.
- Lu (2010) '1-4% additional power': softened to a qualitative
  statement (efficiency gain as a function of the proportion of
  missing baselines), since the figure could not be checked.
- `mallinckrodt2008recommendations`: 'and others' replaced by the full
  five-author list from Crossref.

### Suggestions (polish)

- S1 `[applied]` Each setting now has a stated identity with an
  explanation; simulations describe SEs, coverage, and power.
- S4 `[applied]` Paired MCSEs reported for the between-method SE
  ratio in both settings.
- S5 `[applied, partial]` `mmrm` is used for the Kenward-Roger arm of
  the small-sample add-on; the main grid still uses `nlme::gls`.

### Tests

- `inst/tinytest/test_sim_kernels.R`: updated the info text of the
  ANCOVA-MMRM gap test; added (a) direct ML and REML maximization on
  an imbalanced data set, checking $\hat\phi$ and $\hat\gamma$ against
  ANCOVA to $10^{-6}$; (b) `sim_prepost_inference()` columns, $t$ df,
  per-replication agreement of estimates, and $t$ intervals wider
  than $z$; (c) the Setting 2 point-estimate identity to $10^{-8}$.
  Result: 20 of 20 pass
  (`Rscript -e 'pkgload::load_all("."); tinytest::run_test_dir("inst/tinytest")'`).

## 2. Deferred

- **Frost, Kenward, and Fox (2008) equation numbers (6, 8)** and the
  statement that 'the standard errors are very similar' (kept as
  written) were not checked against the paper (paywalled). The author
  should confirm them.
- **Senn et al. (2000) compound-symmetry claim** not checked; left as
  written.
- **Settings where the identities fail** (Suggestion 2: missing
  baselines in Setting 1, subject-specific times or missing visits
  in Setting 2). Note that missing *follow-up* in Setting 1 does not
  break the identity: by the factorization, the MMRM estimate equals
  ANCOVA on completers (checked with `mmrm`, REML and ML, on three
  data sets with 20% missing follow-up; gaps below $7\times10^{-6}$).
  The manuscript's Limitations and Discussion now say this. Unequal
  allocation was not simulated, though both proofs cover it and **Setting 2 with a Kenward-Roger
  correction**: not simulated; listed in Future research item 7.
- **cLDA (Suggestion 3)**: not implemented; framing already says so.
- **`mmrm` in `renv.lock`**: added to DESCRIPTION Suggests but not
  to the lockfile. Run `Rscript -e 'renv::snapshot()'` in the
  container to pin it.
- **`sim_prepost()` roxygen** still narrates the earlier cell-means
  version of the function. This is code documentation, not
  manuscript text, so it was left alone.
- **FDA 2023 covariate-adjustment guidance** not added (not verified
  in this session).
- **Render**: not run through `tools/render.sh` (the host was
  heavily loaded, and a render stages files in `share/`). Every chunk
  and inline expression was evaluated with `knitr::knit()` to a
  scratch `.md`, with no errors, and the inline values were read
  back. LaTeX compilation of the new Table 3 and Figure 2 is still
  unverified. Run `bash tools/render.sh analysis/report/report.Rmd`
  from the inner repo root.

## 3. New issues found while fixing

- **Misattributed citation `sullivan2022mmrm`.** Its DOI
  (10.1002/sim.9256) resolves to an unrelated paper (Tang, 'Complex
  survival trial design by the product integration method'). The
  title belongs to Schuler A., *Therapeutic Innovation & Regulatory
  Science* 2022;56(1):145-154, doi 10.1007/s43441-021-00348-y (single
  author; arXiv 2108.06621). The entry was replaced by
  `schuler2022mmrm` and both prose uses were corrected; the claim was
  restated as 'argued that ... is assured a power gain only when'.
- **Three other bibliography errors found by a Crossref sweep of
  every DOI:** `mallinckrodt2001type` DOI pointed to an unrelated
  Hauschke and Kieser paper (corrected to
  10.1177/009286150103500418); `lu2009sample` authors were wrong
  (now Lu, Mehrotra, Liu); `wang2024improving` authors, issue, and
  pages were wrong (now Wang and Du, 20(2):585-598).
- **Two-line ATX headings.** '### Extracting the treatment contrast
  from / MMRM coefficients', the Setting 2 analogue, and the Appendix
  A heading were split across two lines, so pandoc would render the
  second line as body text. Joined onto one line each.
